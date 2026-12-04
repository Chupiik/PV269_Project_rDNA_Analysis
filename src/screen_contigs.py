#!/usr/bin/env python3
"""Screen an assembly against the rDNA reference and emit annotation windows.

Motivation
----------
``andro`` costs ~76.5 s per Mb of input (measured 2026-12-01: 5 s fixed +
linear term), so annotating a whole 3.03 Gbp haplotype takes ~65 h per strand
pass. That is 10x over a 6 h walltime and would need ~60,000 CPU-hours for all
462 HPRC haplotypes.

Only ~5-10 % of a haplotype is rDNA-relevant, so we screen first:

1. ``minimap2`` maps the assembly against ``KY962518-ROT`` (45 kb reference).
   Every rDNA repeat unit in the query aligns to it, so hits localise the arrays
   without any sequence scanning by us.
2. Hits whose **alignment block length** (PAF field 11) is below
   ``min_aln_len`` (2 kb) are dropped.  The Stage 1 pilot (job 26260483) showed
   that ``-x asm20 -N 200`` reports ~12 k sub-2 kb alignments scattered over
   non-acrocentric contigs: pure k-mer noise, no rDNA signal, but each one
   created a window.
3. Hits are **clustered** per contig: hits closer than ``merge_gap`` belong to
   one array.  Every cluster is then padded by ``flank`` on each side (so the
   Proximal/Distal junctions survive for Stage 3) and clamped to the contig.
4. The **padded** intervals of a contig are merged wherever they overlap or
   touch, so one rDNA cluster yields exactly **one non-overlapping window**.
   Skipping this step is what blew up the pilot: 3,561 overlapping windows
   covering 7,536 Mb (248 % of a 3.03 Gbp genome) instead of a few dozen.
5. Windows are emitted as BED rows::

       contig  start  end  window_id  aln_bp  n_hits  window_bp  units_est

   ``start``/``end`` are 0-based half-open; ``window_id`` is the exact
   ``samtools faidx`` region (1-based, inclusive), i.e. the string ``andro``
   reports in its ``chrom`` column -- see :func:`src.coords.parse_window_name`.

The windows are extracted with ``samtools faidx contig:start-end`` (bgzf random
access: a 194 kb middle contig takes 0.17 s), so the 3 GB FASTA is never fully
decompressed.

CLI
---
    minimap2 -x asm20 -N 200 -p 0.1 -t 4 ref.fa asm.fa.gz > hits.paf
    python3 -m src.screen_contigs hits.paf --fai asm.fa.gz.fai \
        --out windows.bed --summary windows.json --flank 1000000
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass
from pathlib import Path

if __package__ in (None, ""):  # allow `python3 src/screen_contigs.py`
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from src.fasta_utils import read_fai_lengths  # type: ignore[no-redef]
else:
    from .fasta_utils import read_fai_lengths

#: A PAF hit must cover at least this many bases in the **alignment block**
#: (PAF field 11) to count as rDNA signal. Raised from 1,000 to 2,000 bp after
#: job 26260483: sub-2 kb asm20 hits were spurious noise on non-acrocentric
#: contigs and inflated both the hit count and the window count.
MIN_ALN_LEN = 2_000
#: Hits on the same contig closer than this belong to one array/window.
MERGE_GAP = 200_000
#: Padding on each side of the hit cluster (keeps DJ/PJ flanks for Stage 3).
DEFAULT_FLANK = 1_000_000
#: Hard cap on one window. Only tiled if a *merged* window still exceeds it, so
#: a mis-assembled contig can never explode the extraction input.
MAX_WINDOW = 20_000_000
#: Each 45S hit corresponds to ~1 repeat unit (one 45S anchor per unit).
UNITS_PER_HIT = 1


def _units_est(window: dict) -> int:
    """Rough repeat count for a window: one 45S anchor per repeat unit."""
    return max(1, window["n_hits"] // UNITS_PER_HIT)


@dataclass
class Hit:
    """One PAF alignment to the rDNA reference."""

    contig: str
    q_start: int
    q_end: int
    aln_len: int
    strand: str


def parse_paf(path: str | Path, min_aln_len: int = MIN_ALN_LEN) -> dict[str, list[Hit]]:
    """Parse minimap2 PAF into ``contig -> [Hit]`` (long hits only)."""
    hits: dict[str, list[Hit]] = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            query, q_start, q_end, strand = f[0], int(f[2]), int(f[3]), f[4]
            aln_len = int(f[10])
            if aln_len < min_aln_len:
                continue
            hits.setdefault(query, []).append(Hit(query, q_start, q_end, aln_len, strand))
    return hits


def cluster_hits(hits: list[Hit], merge_gap: int = MERGE_GAP) -> list[dict]:
    """Group the hits of one contig into raw (unpadded) rDNA clusters."""
    clusters: list[dict] = []
    for hit in sorted(hits, key=lambda h: h.q_start):
        if clusters and hit.q_start - clusters[-1]["raw_end"] <= merge_gap:
            clusters[-1]["raw_end"] = max(clusters[-1]["raw_end"], hit.q_end)
            clusters[-1]["n_hits"] += 1
            clusters[-1]["aln_bp"] += hit.aln_len
        else:
            clusters.append(
                {
                    "contig": hit.contig,
                    "raw_start": hit.q_start,
                    "raw_end": hit.q_end,
                    "n_hits": 1,
                    "aln_bp": hit.aln_len,
                }
            )
    return clusters


def merge_padded(intervals: list[dict]) -> list[dict]:
    """Merge padded intervals that overlap **or touch** (``start <= cur_end``).

    This is the step the pilot was missing: ``±flank`` padding makes neighbouring
    clusters of one array overlap, so without it every cluster (and every noise
    hit) produced its own 2 Mb window.
    """
    merged: list[dict] = []
    for interval in sorted(intervals, key=lambda iv: (iv["start"], iv["end"])):
        if merged and interval["start"] <= merged[-1]["end"]:
            merged[-1]["end"] = max(merged[-1]["end"], interval["end"])
            merged[-1]["clusters"].extend(interval["clusters"])
        else:
            merged.append(
                {
                    "start": interval["start"],
                    "end": interval["end"],
                    "clusters": list(interval["clusters"]),
                }
            )
    return merged


def merge_windows(
    hits: list[Hit],
    contig_len: int,
    flank: int = DEFAULT_FLANK,
    merge_gap: int = MERGE_GAP,
    max_window: int = MAX_WINDOW,
) -> list[dict]:
    """Merge per-contig hits into padded, clipped, **non-overlapping** windows.

    Pipeline::

        hits -> clusters (<= merge_gap apart) -> pad by +/-flank, clamp to
        [0, contig_len] -> merge overlapping/touching padded intervals -> window

    ``max_window`` is only a guard rail: if a *merged* window is still larger it
    is tiled into consecutive chunks, so every hit stays inside some window
    instead of the outer part of a pathological contig being dropped.
    """
    if not hits or contig_len <= 0:
        return []

    padded = [
        {
            "start": max(0, cluster["raw_start"] - flank),
            "end": min(contig_len, cluster["raw_end"] + flank),
            "clusters": [cluster],
        }
        for cluster in cluster_hits(hits, merge_gap)
    ]

    windows: list[dict] = []
    for merged in merge_padded(padded):
        contig = merged["clusters"][0]["contig"]
        span = merged["end"] - merged["start"]
        n_tiles = max(1, -(-span // max_window))  # ceiling division
        for tile in range(n_tiles):
            tile_start = merged["start"] + tile * max_window
            tile_end = min(merged["end"], tile_start + max_window)
            # a cluster belongs to the tile that contains its midpoint
            members = [
                cluster
                for cluster in merged["clusters"]
                if tile_start <= (cluster["raw_start"] + cluster["raw_end"]) // 2 < tile_end
            ]
            windows.append(
                {
                    "contig": contig,
                    "start": tile_start,
                    "end": tile_end,
                    # faidx region form (1-based, inclusive) -> identical to the
                    # `chrom` value andro writes for this window's features
                    "window_id": f"{contig}:{tile_start + 1}-{tile_end}",
                    "hit_start": min((c["raw_start"] for c in members), default=tile_start),
                    "hit_end": max((c["raw_end"] for c in members), default=tile_end),
                    "n_hits": sum(c["n_hits"] for c in members),
                    "aln_bp": sum(c["aln_bp"] for c in members),
                    "n_clusters": len(members),
                    "tile": tile,
                    "n_tiles": n_tiles,
                    "index": len(windows),
                }
            )
    return windows


def build_windows(
    paf_path: str | Path,
    fai_path: str | Path,
    flank: int = DEFAULT_FLANK,
    min_aln_len: int = MIN_ALN_LEN,
    merge_gap: int = MERGE_GAP,
) -> tuple[list[dict], dict[str, list[Hit]]]:
    """Screen helper: PAF + .fai -> windows (list) and the raw hits (dict)."""
    lengths = read_fai_lengths(fai_path)
    hits = parse_paf(paf_path, min_aln_len=min_aln_len)
    windows: list[dict] = []
    for contig, contig_hits in hits.items():
        contig_len = lengths.get(contig)
        if not contig_len:
            print(f"warning: contig {contig} absent from .fai", file=sys.stderr)
            continue
        windows.extend(merge_windows(contig_hits, contig_len, flank=flank, merge_gap=merge_gap))
    windows.sort(key=lambda w: (w["contig"], w["start"]))
    return windows, hits


def write_windows(windows: list[dict], out_path: str | Path) -> None:
    """Write windows as a BED6-style table plus estimated unit counts.

    ``start``/``end`` are 0-based half-open; ``window_id`` is the samtools faidx
    region (1-based, inclusive) and therefore also the ``chrom`` value that
    ``andro`` writes for the features of that window.
    """
    with open(out_path, "w") as fh:
        fh.write(
            "#contig\tstart\tend\twindow_id\taln_bp\tn_hits\twindow_bp\tunits_est"
            "\t(start/end are 0-based half-open; window_id = faidx region, "
            "1-based inclusive)\n"
        )
        for w in windows:
            units_est = _units_est(w)
            fh.write(
                f"{w['contig']}\t{w['start']}\t{w['end']}\t{w['window_id']}\t"
                f"{w['aln_bp']}\t{w['n_hits']}\t{w['end'] - w['start']}\t{units_est}\n"
            )


def summarise(windows: list[dict], hits: dict[str, list[Hit]], fai_path: str | Path) -> dict:
    """Screening summary used for the Stage 2 QC report and cost projection."""
    lengths = read_fai_lengths(fai_path)
    genome_bp = sum(lengths.values())
    window_bp = sum(w["end"] - w["start"] for w in windows)
    return {
        "genome_bp": genome_bp,
        "n_contigs_total": len(lengths),
        "n_contigs_with_hits": len(hits),
        "n_hits": sum(len(v) for v in hits.values()),
        "n_clusters": sum(w.get("n_clusters", 0) for w in windows),
        "n_windows": len(windows),
        "window_bp": window_bp,
        "window_fraction": round(window_bp / genome_bp, 4) if genome_bp else 0.0,
        "estimated_units": sum(_units_est(w) for w in windows),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="rDNA screening: PAF -> windows")
    parser.add_argument("paf", help="minimap2 PAF (assembly vs KY962518-ROT)")
    parser.add_argument("--fai", required=True, help="assembly .fai (contig lengths)")
    parser.add_argument("--out", required=True, help="window table to write")
    parser.add_argument("--summary", help="optional JSON summary")
    parser.add_argument("--ids", help="optional file with one faidx region per window")
    parser.add_argument("--flank", type=int, default=DEFAULT_FLANK)
    parser.add_argument(
        "--min-aln-len",
        type=int,
        default=MIN_ALN_LEN,
        help=f"minimum PAF alignment block length in bp (default {MIN_ALN_LEN})",
    )
    parser.add_argument("--merge-gap", type=int, default=MERGE_GAP)
    args = parser.parse_args(argv)

    windows, hits = build_windows(
        args.paf,
        args.fai,
        flank=args.flank,
        min_aln_len=args.min_aln_len,
        merge_gap=args.merge_gap,
    )

    write_windows(windows, args.out)
    if args.ids:
        with open(args.ids, "w") as fh:
            for w in windows:
                fh.write(f"{w['window_id']}\n")
    summary = summarise(windows, hits, args.fai)
    if args.summary:
        Path(args.summary).write_text(json.dumps(summary, indent=2) + "\n")

    print(json.dumps(summary, indent=2))
    if not windows:
        print("WARNING: no rDNA windows found -- check the screen parameters", file=sys.stderr)
        return 3
    return 0


def _self_test() -> int:
    """Regression test of the screen -> pad -> merge -> clip logic (in memory)."""
    import tempfile

    # ---- 1. one hit -> one padded window, clipped at the contig start -------
    single = merge_windows([Hit("ctg1", 100, 1100, 1_000, "+")], contig_len=5_000_000)
    assert len(single) == 1, single
    assert single[0]["start"] == 0            # clipped at the contig start
    assert single[0]["end"] == 1_001_100
    # window_id is the faidx region form (1-based inclusive) that andro reports
    assert single[0]["window_id"] == "ctg1:1-1001100", single[0]["window_id"]

    # ---- 2. clustering: hits <= merge_gap apart are one array --------------
    near = [Hit("c", 100, 1100, 1_000, "+"), Hit("c", 50_000, 51_000, 1_000, "+")]
    far = [Hit("c", 100, 1100, 1_000, "+"), Hit("c", 600_000, 601_000, 1_000, "+")]
    assert len(merge_windows(near, 5_000_000, flank=0)) == 1
    assert len(merge_windows(far, 5_000_000, flank=0)) == 2

    # ---- 3. THE PILOT BUG (job 26260483) -----------------------------------
    # Two separate clusters 255 kb apart, each padded by +/-1 Mb, overlap after
    # padding and MUST collapse into a single window. Without this merge the
    # pilot emitted 3,561 overlapping windows / 7,536 Mb (248 % of the genome).
    two_clusters = [
        Hit("c", 0, 45_000, 45_000, "+"),
        Hit("c", 300_000, 345_000, 45_000, "+"),
    ]
    assert len(cluster_hits(two_clusters)) == 2          # they are 2 clusters...
    merged = merge_windows(two_clusters, 5_000_000)      # ...but 1 window
    assert len(merged) == 1, merged
    assert (merged[0]["start"], merged[0]["end"]) == (0, 1_345_000), merged[0]
    assert merged[0]["n_hits"] == 2 and merged[0]["n_clusters"] == 2

    # ---- 4. exactly adjacent padded intervals merge as well ----------------
    adjacent = merge_windows(
        [Hit("c", 0, 45_000, 45_000, "+"), Hit("c", 2_045_000, 2_090_000, 45_000, "+")],
        5_000_000,
    )
    assert len(adjacent) == 1, adjacent
    assert (adjacent[0]["start"], adjacent[0]["end"]) == (0, 3_090_000), adjacent[0]

    # ---- 5. a 47-window pilot contig (JBIRDD010000049.1) -> ONE window -----
    # 47 hits 345 kb apart: the old code made 47 x 2 Mb overlapping windows.
    dense = [Hit("dense", i * 300_000, i * 300_000 + 45_000, 45_000, "+") for i in range(47)]
    dense_windows = merge_windows(dense, 20_000_000)
    assert len(dense_windows) == 1, len(dense_windows)
    assert dense_windows[0]["end"] - dense_windows[0]["start"] == 14_845_000, dense_windows[0]
    assert sum(w["n_hits"] for w in dense_windows) == len(dense)   # no hit lost

    # ---- 6. windows of one contig never overlap, never leave the contig ----
    mixed = [
        Hit("m", start, start + 45_000, 45_000, "+")
        for start in (0, 3_000_000, 3_400_000, 3_600_000, 12_000_000)
    ]
    windows = merge_windows(mixed, 15_000_000)
    ordered = sorted(windows, key=lambda w: w["start"])
    for left, right in zip(ordered, ordered[1:]):
        assert left["end"] < right["start"], (left, right)
    assert all(0 <= w["start"] < w["end"] <= 15_000_000 for w in windows)

    # ---- 7. max_window guard rail: tile, never drop a hit ------------------
    tiled = merge_windows(
        [Hit("c", 2_000_000, 2_100_000, 100_000, "+")], contig_len=50_000_000, flank=40_000_000
    )
    assert len(tiled) == 3, tiled                      # 42.1 Mb -> 20 + 20 + 2.1 Mb
    assert all(w["end"] - w["start"] <= MAX_WINDOW for w in tiled)
    assert tiled[-1]["end"] == 42_100_000
    assert sum(w["n_hits"] for w in tiled) == 1

    # ---- 8. empty input ----------------------------------------------------
    assert merge_windows([], 1_000) == []

    # ---- 9. PAF filter: alignment block length >= MIN_ALN_LEN (2 kb) -------
    def paf_line(contig: str, q_start: int, q_end: int, aln: int) -> str:
        return "\t".join(
            [contig, "10000000", str(q_start), str(q_end), "+", "ref",
             "44838", "0", str(aln), str(aln - 20), str(aln), "60"]
        )

    with tempfile.NamedTemporaryFile("w", suffix=".paf", delete=False) as tmp:
        tmp.write(paf_line("ctg_keep", 100, 2_200, 2_100) + "\n")
        tmp.write(paf_line("ctg_boundary", 100, 2_100, 2_000) + "\n")   # kept
        tmp.write(paf_line("ctg_short", 0, 500, 500) + "\n")            # dropped
        tmp.write(paf_line("ctg_noise", 0, 1_500, 1_500) + "\n")        # dropped
        name = tmp.name
    parsed = parse_paf(name)
    assert set(parsed) == {"ctg_keep", "ctg_boundary"}, parsed
    assert parsed["ctg_keep"][0].aln_len == 2_100
    # the same file at the old threshold keeps the spurious 1.5 kb hit
    assert "ctg_noise" in parse_paf(name, min_aln_len=1_000)

    print("src.screen_contigs self-test: all assertions passed")
    return 0


if __name__ == "__main__":  # pragma: no cover
    if len(sys.argv) == 2 and sys.argv[1] == "--self-test":
        raise SystemExit(_self_test())
    raise SystemExit(main())
