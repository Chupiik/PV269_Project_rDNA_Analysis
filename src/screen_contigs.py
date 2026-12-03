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
2. Hits are merged per contig into windows (hits closer than ``merge_gap`` are
   one array) and padded by ``flank`` on each side so the Proximal/Distal
   junctions survive for Stage 3.
3. Windows are clipped to contig bounds and to ``max_window`` bp, then returned
   as BED rows: ``contig  start  end  window_id  n_hits  n_units_est  strand``.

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

#: A PAF hit must cover at least this many query bases to count as rDNA signal.
MIN_ALN_LEN = 1_000
#: Hits on the same contig closer than this belong to one array/window.
MERGE_GAP = 200_000
#: Padding on each side of the hit cluster (keeps DJ/PJ flanks for Stage 3).
DEFAULT_FLANK = 1_000_000
#: Hard cap on one window, so a mis-assembled contig cannot explode the input.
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


def merge_windows(
    hits: list[Hit],
    contig_len: int,
    flank: int = DEFAULT_FLANK,
    merge_gap: int = MERGE_GAP,
    max_window: int = MAX_WINDOW,
) -> list[dict]:
    """Merge per-contig hits into padded, clipped annotation windows."""
    if not hits:
        return []
    ordered = sorted(hits, key=lambda h: h.q_start)
    clusters: list[dict] = []
    for hit in ordered:
        if clusters and hit.q_start - clusters[-1]["raw_end"] <= merge_gap:
            clusters[-1]["raw_end"] = max(clusters[-1]["raw_end"], hit.q_end)
            clusters[-1]["n_hits"] += 1
            clusters[-1]["aln_bp"] += hit.aln_len
        else:
            clusters.append(
                {
                    "raw_start": hit.q_start,
                    "raw_end": hit.q_end,
                    "n_hits": 1,
                    "aln_bp": hit.aln_len,
                    "contig": hit.contig,
                }
            )
    windows: list[dict] = []
    for index, cluster in enumerate(clusters):
        start = max(0, cluster["raw_start"] - flank)
        end = min(contig_len, cluster["raw_end"] + flank)
        if end - start > max_window:  # centre the cap on the hit cluster
            mid = (cluster["raw_start"] + cluster["raw_end"]) // 2
            start = max(0, mid - max_window // 2)
            end = min(contig_len, start + max_window)
        windows.append(
            {
                "contig": cluster["contig"],
                "start": start,
                "end": end,
                "window_id": f"{cluster['contig']}:{start}-{end}",
                "hit_start": cluster["raw_start"],
                "hit_end": cluster["raw_end"],
                "n_hits": cluster["n_hits"],
                "aln_bp": cluster["aln_bp"],
                "index": index,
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
            continue
        windows.extend(merge_windows(contig_hits, contig_len, flank=flank, merge_gap=merge_gap))
    windows.sort(key=lambda w: (w["contig"], w["start"]))
    return windows, hits


def write_windows(windows: list[dict], out_path: str | Path) -> None:
    """Write windows as a BED6-style table plus estimated unit counts."""
    with open(out_path, "w") as fh:
        fh.write("#contig\tstart\tend\twindow_id\taln_bp\tn_hits\twindow_bp\tunits_est\n")
        for w in windows:
            units_est = _units_est(w)
            fh.write(
                f"{w['contig']}\t{w['start']}\t{w['end']}\t{w['window_id']}\t"
                f"{w['aln_bp']}\t{w['n_hits']}\t{w['end'] - w['start']}\t{units_est}\n"
            )


def summarise(windows: list[dict], hits: dict[str, list[Hit]], fai_path: str | Path) -> dict:
    """Screening summary used for the pilot QC report and cost projection."""
    lengths = read_fai_lengths(fai_path)
    genome_bp = sum(lengths.values())
    window_bp = sum(w["end"] - w["start"] for w in windows)
    return {
        "genome_bp": genome_bp,
        "n_contigs_total": len(lengths),
        "n_contigs_with_hits": len(hits),
        "n_hits": sum(len(v) for v in hits.values()),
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
    parser.add_argument("--min-aln-len", type=int, default=MIN_ALN_LEN)
    parser.add_argument("--merge-gap", type=int, default=MERGE_GAP)
    args = parser.parse_args(argv)

    lengths = read_fai_lengths(args.fai)
    hits = parse_paf(args.paf, min_aln_len=args.min_aln_len)
    windows: list[dict] = []
    for contig, contig_hits in hits.items():
        contig_len = lengths.get(contig)
        if not contig_len:
            print(f"warning: contig {contig} absent from .fai", file=sys.stderr)
            continue
        windows.extend(
            merge_windows(contig_hits, contig_len, flank=args.flank, merge_gap=args.merge_gap)
        )
    windows.sort(key=lambda w: (w["contig"], w["start"]))

    write_windows(windows, args.out)
    if args.ids:
        with open(args.ids, "w") as fh:
            for w in windows:
                fh.write(f"{w['contig']}:{w['start'] + 1}-{w['end']}\n")
    summary = summarise(windows, hits, args.fai)
    if args.summary:
        Path(args.summary).write_text(json.dumps(summary, indent=2) + "\n")

    print(json.dumps(summary, indent=2))
    if not windows:
        print("WARNING: no rDNA windows found -- check the screen parameters", file=sys.stderr)
        return 3
    return 0


def _self_test() -> int:
    """Tiny regression test of the merging/clipping logic."""
    import tempfile

    paf_line = "\t".join(
        ["ctg1", "10000000", "100", "1100", "+", "ref", "44838", "0", "1000", "980", "1000", "60"]
    )
    hits = {"ctg1": [Hit("ctg1", 100, 1100, 1000, "+")]}
    windows = merge_windows(hits["ctg1"], contig_len=5_000_000, flank=1_000_000)
    assert len(windows) == 1
    assert windows[0]["start"] == 0          # clipped at contig start
    assert windows[0]["end"] == 1_001_100

    # Two hits 50 kb apart merge; 500 kb apart split into two windows.
    near = [Hit("c", 100, 1100, 1000, "+"), Hit("c", 50_000, 51_000, 1000, "+")]
    far = [Hit("c", 100, 1100, 1000, "+"), Hit("c", 600_000, 601_000, 1000, "+")]
    assert len(merge_windows(near, 5_000_000, flank=0)) == 1
    assert len(merge_windows(far, 5_000_000, flank=0)) == 2

    # max_window cap
    capped = merge_windows([Hit("c", 2_000_000, 2_100_000, 100_000, "+")],
                           contig_len=50_000_000, flank=40_000_000)
    assert capped[0]["end"] - capped[0]["start"] <= MAX_WINDOW

    with tempfile.NamedTemporaryFile("w", suffix=".paf", delete=False) as tmp:
        tmp.write(paf_line + "\n")
        tmp.write("\t".join(["ctg2", "999", "0", "500", "+", "ref", "44838", "0", "500",
                             "480", "500", "60"]) + "\n")  # too short -> filtered
        name = tmp.name
    parsed = parse_paf(name, min_aln_len=1_000)
    assert set(parsed) == {"ctg1"}, parsed
    print("src.screen_contigs self-test: all assertions passed")
    return 0


if __name__ == "__main__":  # pragma: no cover
    if len(sys.argv) == 2 and sys.argv[1] == "--self-test":
        raise SystemExit(_self_test())
    raise SystemExit(main())
