#!/usr/bin/env python3
"""Derive the 45S rDNA array landmarks of T2T-CHM13 (chr13/14/15/21/22).

WHY
---
Stage 3 must decide, for every haplotype rDNA array, whether the contig carries
the flanking Distal Junction (DJ, ~380 kb telomeric of the array) and Proximal
Junction (PJ, ~207 kb centromeric of the array), and whether the contig crosses
the centromere into **unique q-arm** sequence (the only way to name the
chromosome: the acrocentric p-arms and centromeres are shared between chr13/14/
15/21/22 and cannot discriminate).

The CHM13 assembly ships without an index and is **not** decompressed here: a
symlink is placed in the work dir and ``samtools faidx`` writes ``.fai``/``.gzi``
next to it, so the read-only data dir is never touched and no 3.1 GB copy is
made (CHM13 is BGZF -> random access works through the symlink).

Two measurements are made per acrocentric chromosome:

1. **Array boundaries** -- ``minimap2 -x asm20`` of ``KY962518-ROT`` (the 44,838 bp
   canonical unit) against the whole chromosome. The array is the cluster of
   tandem hits (start-to-start spacing ~<= 3 units); ``array_start``/``array_end``
   are the outer hit coordinates. All five arrays sit < 10 Mb from the p-arm
   telomere and on the ``+`` strand relative to ROT.
2. **Junction intervals** -- DJ = ``[array_start - 380 kb, array_start)`` on the
   telomeric side, PJ = ``[array_end, array_end + 207 kb)`` on the centromeric
   side. A contig carrying both is *Complete*.

Chromosome assignment deliberately does **not** use a derived "unique q-arm
start": the acrocentric p-arms and centromeres are themselves full of satellite
and segmental-duplication sequence with chromosome-specific sub-structure, so a
k-mer uniqueness scan cannot separate "p-arm satellite" from "centromere" from
"q-arm" reliably. Assignment is instead left to ``minimap2`` MAPQ in
``src/qc_and_assign.py``: acrocentric p-arm/centromere sequence aligns equally
well to all five chromosomes (MAPQ 0), so only a long **high-MAPQ** alignment
centromeric of the PJ is chromosome-specific.

Output: ``results/qc/chm13_rdna_arrays.tsv``. The values are transcribed into
``src/config.py`` (single source of truth for the pipeline); re-run this script
to verify or refresh them.


Usage
-----
    python3 scripts/diagnostics/define_chm13_arrays.py            # full run
    python3 scripts/diagnostics/define_chm13_arrays.py --span 20000000
"""

from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT))

from src import config  # noqa: E402

#: PanSN names of the CHM13 acrocentric chromosomes we care about.
TARGETS = {chrom: f"CHM13#0#{chrom}" for chrom in config.ACROCENTRIC_CHROMS}

#: A tandem array is a run of hits whose start-to-start spacing stays small.
MAX_TANDEM_GAP = 3 * config.CANONICAL_UNIT_LEN
#: Clusters further apart than this are treated as different arrays.
MAX_ARRAY_GAP = 500_000
#: Ignore hits shorter than this (k-mer noise carries no rDNA signal).
MIN_HIT_ALEN = 10_000
#: Bins sized for the k-mer uniqueness scan.
BIN_LEN = 10_000
KMER = 24
#: Unique sequence: >= this fraction of 24-mers occur exactly once.
UNIQUE_FRACTION = 0.85
#: Require this many consecutive unique bins before accepting the boundary.
UNIQUE_RUN = 5


def run(cmd: list[str], **kwargs) -> subprocess.CompletedProcess:
    """Run a command, echoing it, and fail loudly on a non-zero exit code."""
    print(f"  $ {' '.join(str(c) for c in cmd)}", flush=True)
    return subprocess.run([str(c) for c in cmd], check=True, **kwargs)


def ensure_index(chm13: Path, work: Path, samtools: str) -> Path:
    """Symlink CHM13 into ``work`` and build ``.fai``/``.gzi`` next to the link."""
    work.mkdir(parents=True, exist_ok=True)
    link = work / "chm13.fa.gz"
    if not link.exists():
        link.symlink_to(chm13.resolve())
    if not Path(f"{link}.fai").is_file():
        run([samtools, "faidx", link], stderr=subprocess.DEVNULL)
    return link


def extract_chromosomes(link: Path, samtools: str, out_fa: Path, span: int | None) -> None:
    """Write the acrocentric chromosomes (optionally truncated to ``span`` bp)."""
    with open(out_fa, "w") as out:
        for pansn in TARGETS.values():
            region = f"{pansn}:{1}-{span}" if span else pansn
            run([samtools, "faidx", link, region],
                stdout=out, stderr=subprocess.DEVNULL)


def screen_arrays(ref_fa: Path, minimap2: str, threads: int, out_paf: Path) -> None:
    """Align the canonical rDNA unit against the acrocentric chromosomes."""
    with open(out_paf, "w") as out:
        run([minimap2, "-x", "asm20", "-N", "2000", "-p", "0.01",
             "-t", str(threads), ref_fa, config.ANDRO_REFERENCE],
            stdout=out, stderr=subprocess.DEVNULL)


def read_paf(path: Path) -> dict[str, list[tuple[int, int, int, str]]]:
    """``{target: [(tstart, tend, aln_block_len, strand), ...]}`` for real hits."""
    hits: dict[str, list[tuple[int, int, int, str]]] = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            strand, target = f[4], f[5]
            tstart, tend = int(f[7]), int(f[8])
            alen = int(f[10])
            if alen < MIN_HIT_ALEN:
                continue
            hits.setdefault(target, []).append((tstart, tend, alen, strand))
    return hits


def find_arrays(hits: list[tuple[int, int, int, str]]) -> list[dict]:
    """Cluster tandem hits into arrays and report their outer boundaries."""
    rows = sorted(hits)
    clusters: list[list[tuple[int, int, int, str]]] = []
    current = [rows[0]]
    for prev, row in zip(rows, rows[1:]):
        if row[0] - prev[0] > MAX_ARRAY_GAP:
            clusters.append(current)
            current = [row]
        else:
            current.append(row)
    clusters.append(current)

    arrays = []
    for cluster in clusters:
        starts = [c[0] for c in cluster]
        gaps = [b - a for a, b in zip(starts, starts[1:])]
        tandem = sum(1 for g in gaps if g <= MAX_TANDEM_GAP)
        arrays.append(
            {
                "start": starts[0],
                "end": max(c[1] for c in cluster),
                "hits": len(cluster),
                "tandem_fraction": (tandem / len(gaps)) if gaps else 0.0,
                "median_gap": sorted(gaps)[len(gaps) // 2] if gaps else 0,
                "strands": sorted({c[3] for c in cluster}),
            }
        )
    return arrays


def fetch(link: Path, samtools: str, region: str) -> str:
    """Return the uppercase sequence of one faidx region."""
    proc = subprocess.run([samtools, "faidx", str(link), region],
                          check=True, capture_output=True, text=True)
    return "".join(line.strip() for line in proc.stdout.splitlines()
                   if not line.startswith(">")).upper()


def repeat_fraction(seq: str) -> float:
    """Fraction of 10 kb bins that are low-complexity (satellite / SD) sequence.

    Diagnostic only -- it documents that the region centromeric of the array is
    repeat-rich, which is why chromosome assignment relies on alignment MAPQ
    instead of a uniqueness scan.
    """
    bins = 0
    low = 0
    for i in range(0, len(seq) - BIN_LEN + 1, BIN_LEN):
        window = seq[i:i + BIN_LEN]
        bins += 1
        if window.count("N") > BIN_LEN // 10:
            low += 1
            continue
        kmers = [window[j:j + KMER] for j in range(0, len(window) - KMER + 1)]
        counts: dict[str, int] = {}
        for kmer in kmers:
            counts[kmer] = counts.get(kmer, 0) + 1
        if sum(1 for v in counts.values() if v == 1) / len(kmers) < UNIQUE_FRACTION:
            low += 1
    return (low / bins) if bins else 0.0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--chm13", type=Path, default=config.CHM13_FASTA)
    parser.add_argument("--work", type=Path, default=PROJECT / "tmp" / "chm13",
                        help="dir for the symlink, index, FASTA subset and PAF")
    parser.add_argument("--out", type=Path,
                        default=config.QC_DIR / "chm13_rdna_arrays.tsv")
    parser.add_argument("--span", type=int, default=None,
                        help="only scan the first SPAN bp of each chromosome")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--qarm-scan", type=int, default=8_000_000,
                        help="bp centromeric of each array scanned for the repeat "
                             "fraction diagnostic")
    args = parser.parse_args(argv)

    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    samtools = config.SAMTOOLS_BIN
    minimap2 = config.MINIMAP2_BIN
    if not os.path.isabs(minimap2):
        print(f"error: minimap2 must be an absolute path, got {minimap2!r} "
              "(set $MINIMAP2_BIN)", file=sys.stderr)
        return 2

    print("[1/5] index CHM13 through a symlink (read-only data dir untouched)")
    link = ensure_index(args.chm13, args.work, samtools)

    print("[2/5] extract acrocentric chromosomes")
    subset = args.work / "chm13_acro.fa"
    extract_chromosomes(link, samtools, subset, args.span)
    print(f"      {subset} ({subset.stat().st_size / 1e6:.0f} MB)")

    print("[3/5] minimap2 -x asm20 KY962518-ROT vs acrocentric chromosomes")
    paf = args.work / "rot_vs_acro.paf"
    screen_arrays(subset, minimap2, args.threads, paf)
    hits = read_paf(paf)
    print(f"      {paf} ({sum(len(v) for v in hits.values())} hits)")

    print("[4/5] array boundaries + unique q-arm start")
    rows: list[dict] = []
    for chrom in config.ACROCENTRIC_CHROMS:
        pansn = TARGETS[chrom]
        candidates = [pansn, f"{pansn}:1-{args.span}"]
        chrom_hits = next((hits[c] for c in candidates if c in hits), [])
        if not chrom_hits:
            print(f"      {chrom}: NO HITS -- check --span / contig naming")
            continue
        arrays = [a for a in find_arrays(chrom_hits) if a["hits"] >= 2]
        if not arrays:
            print(f"      {chrom}: no tandem cluster")
            continue
        biggest = max(arrays, key=lambda a: a["end"] - a["start"])
        start, end = biggest["start"], biggest["end"]
        region = f"{pansn}:{end + 1}-{end + args.qarm_scan}"
        pj_repeat_fraction = repeat_fraction(fetch(link, samtools, region))
        rows.append(
            {
                "chr": chrom,
                "array_start": start,
                "array_end": end,
                "array_len": end - start,
                "approx_units": round((end - start) / config.CANONICAL_UNIT_LEN, 1),
                "array_strand": "".join(biggest["strands"]),
                "n_hits": biggest["hits"],
                "median_unit_gap": biggest["median_gap"],
                "dist_to_p_telomere": start,
                "dj_start": max(0, start - config.DJ_FLANK_LEN),
                "dj_end": start,
                "pj_start": end,
                "pj_end": end + config.PJ_FLANK_LEN,
                "pj_side_repeat_fraction": round(pj_repeat_fraction, 3),
                "n_clusters": len(arrays),
            }
        )
        print(f"      {chrom}: array {start:,}-{end:,} "
              f"({(end - start) / 1e6:.2f} Mb, ~{rows[-1]['approx_units']} units, "
              f"strand {rows[-1]['array_strand']}); DJ {rows[-1]['dj_start']:,}-"
              f"{start:,}; PJ {end:,}-{rows[-1]['pj_end']:,}; "
              f"repeat-rich bins centromeric of the array: "
              f"{pj_repeat_fraction:.0%}")

    if not rows:
        print("error: no arrays found", file=sys.stderr)
        return 1

    print("[5/5] write table")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"      {args.out}")

    total_bp = sum(r["array_len"] for r in rows)
    print(f"\nCHM13 rDNA arrays: {len(rows)} arrays, {total_bp / 1e6:.2f} Mb, "
          f"~{total_bp / config.CANONICAL_UNIT_LEN:.0f} canonical units")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
