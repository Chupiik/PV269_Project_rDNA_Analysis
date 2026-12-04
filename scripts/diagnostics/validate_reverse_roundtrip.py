#!/usr/bin/env python3
"""Live end-to-end check of the reverse-strand (``-``) path on real cohort data.

WHAT IS BEING PROVEN
--------------------
``andro`` cannot see reverse-complemented arrays, so Stage 2 ran a second pass on
reverse-complemented windows.  Two things therefore have to hold for the 66
reverse units in ``results/tables/units_master.tsv``:

1. **Coordinate round trip (Rule 3).**  A ``.rev.bed`` row is window-local *and*
   in the RC frame.  ``coords.window_bed_to_contig(chrom, start, end, "-")`` must
   put it back on the full contig.  This script recomputes the lift straight from
   ``results/bed/<tag>.rev.bed`` and checks it against the published
   ``units_master.tsv`` row -- and prints the reverse mapping back to the local
   window interval, so the arithmetic is auditable both ways.
2. **Biological truth (strand + length).**  The lifted interval is sliced out of
   the ``.fa.gz`` assembly with ``samtools faidx`` and aligned to the canonical
   unit ``KY962518-ROT.fa`` with ``minimap2``.  A real ``-`` unit must align on the
   **reverse** strand with an alignment block of **~44.8 kb**.

``asm20`` is the default preset: array units are ~92 % identical to ROT, so
``asm5`` (tuned for <5 % divergence) truncates the alignment and would produce a
false length failure.  ``--preset`` overrides it.

Usage
-----
    python3 scripts/diagnostics/validate_reverse_roundtrip.py            # 4 units
    python3 scripts/diagnostics/validate_reverse_roundtrip.py --want 6
    python3 scripts/diagnostics/validate_reverse_roundtrip.py --tag HG02922_hap1

Exit code 0 = every selected unit passed, 1 = at least one failure.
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

from src import coords, config  # noqa: E402

#: Padding added on each side of the lifted unit before extraction (bp).
PAD = 2_000
#: Allowed deviation of the alignment block from the canonical unit (bp).
LEN_TOLERANCE = 0.10 * config.CANONICAL_UNIT_LEN


def read_units(path: Path) -> list[dict[str, str]]:
    """Read ``results/tables/units_master.tsv``."""
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def pick_targets(rows: list[dict[str, str]], want: int,
                 only_tag: str | None = None) -> list[dict[str, str]]:
    """Choose reverse units to test, one per haplotype, longest arrays first."""
    reverse = [r for r in rows if r["strand"] == "-" and r["len_reliable"] == "True"]
    if only_tag:
        reverse = [r for r in reverse if r["tag"] == only_tag]

    # rank haplotypes by how many reverse units they carry (bigger array = better test)
    per_tag: dict[str, int] = {}
    for row in reverse:
        per_tag[row["tag"]] = per_tag.get(row["tag"], 0) + 1
    ordered_tags = sorted(per_tag, key=lambda t: (-per_tag[t], t))

    chosen: list[dict[str, str]] = []
    for tag in ordered_tags:
        candidates = sorted(
            (r for r in reverse if r["tag"] == tag),
            key=lambda r: int(r["unit_index"]),
        )
        # prefer a middle unit: both neighbours exist, so the length came from
        # 45S anchor spacing rather than from an array edge
        middle = candidates[len(candidates) // 2]
        chosen.append(middle)
        if len(chosen) >= want:
            break
    return chosen


def reverse_lift_check(unit: dict[str, str], bed_path: Path) -> tuple[str, str]:
    """Re-lift every ``RDNA`` row of the source BED and find the one that matches.

    Returns ``(status, detail)`` where status is ``ok``/``FAILED``.
    """
    want = (int(unit["start"]), int(unit["end"]))
    window = unit["window_id"]
    ref = coords.parse_window_name(window)
    hit = None
    with open(bed_path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4 or f[3] != config.UNIT_FEATURE or f[0] != window:
                continue
            if coords.window_bed_to_contig(window, int(f[1]), int(f[2]), "-") == want:
                hit = (int(f[1]), int(f[2]))
                break
    if hit is None:
        return "FAILED", "no .rev.bed row lifts to the published interval"

    # the inverse mapping must also reproduce the original window-local interval
    local = (ref.win_len - (want[1] - ref.win_start),
             ref.win_len - (want[0] - ref.win_start))
    if local != hit:
        return "FAILED", f"inverse mapping {local} != BED row {hit}"
    return "ok", (f"window-local {hit[0]:,}-{hit[1]:,} -> contig {want[0]:,}-{want[1]:,} "
                  f"(win {window.rsplit(':', 1)[-1]}, len {ref.win_len:,})")


def slice_fasta(fasta: str, contig: str, start: int, end: int, contig_len: int,
                samtools: str, out_fa: Path) -> tuple[int, int]:
    """``samtools faidx`` one unit +/- PAD; returns the 1-based inclusive region."""
    region_start = max(1, start - PAD + 1)          # start is 0-based half-open
    region_end = end + PAD
    if contig_len:
        region_end = min(region_end, contig_len)
    with open(out_fa, "w") as out:
        subprocess.run([samtools, "faidx", fasta, f"{contig}:{region_start}-{region_end}"],
                       check=True, stdout=out, stderr=subprocess.DEVNULL)
    return region_start, region_end


def align_to_rot(slice_fa: Path, minimap2: str, preset: str, out_paf: Path) -> dict:
    """Align the slice to ``KY962518-ROT`` and return the best PAF hit."""
    with open(out_paf, "w") as out:
        subprocess.run(
            [minimap2, "-x", preset, "-c", "--cs=long", "-t", "1",
             str(config.ANDRO_REFERENCE), str(slice_fa)],
            check=True, stdout=out, stderr=subprocess.DEVNULL,
        )
    best: dict | None = None
    with open(out_paf) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            hit = {
                "qstart": int(f[2]), "qend": int(f[3]), "strand": f[4],
                "target": f[5], "nmatch": int(f[9]), "alen": int(f[10]),
                "mapq": int(f[11]),
            }
            if best is None or hit["alen"] > best["alen"]:
                best = hit
    return best or {}


def assembly_path(tag: str, manifest: Path | None = None) -> str:
    """Resolve the bgzf FASTA path of a haplotype from ``results/qc/manifest.tsv``."""
    manifest = manifest or (config.QC_DIR / "manifest.tsv")
    with open(manifest, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if f"{row['sample_id'].strip()}_{row['hap'].strip()}" == tag:
                return row["path"]
    raise KeyError(f"{tag} not found in {manifest}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--units", type=Path,
                        default=config.TABLES_DIR / "units_master.tsv",
                        help="per-unit table from `python3 -m src.parse_bed`")
    parser.add_argument("--want", type=int, default=4, help="how many - units to test")
    parser.add_argument("--tag", default=None, help="restrict to one haplotype")
    parser.add_argument("--preset", default="asm20", help="minimap2 preset (default asm20)")
    parser.add_argument("--work", type=Path, default=PROJECT / "tmp" / "revcheck")
    parser.add_argument("--out", type=Path,
                        default=config.QC_DIR / "reverse_roundtrip.tsv")
    args = parser.parse_args(argv)

    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    samtools = config.SAMTOOLS_BIN
    minimap2 = config.MINIMAP2_BIN
    if not os.path.isabs(minimap2):
        print(f"error: minimap2 is not an absolute path ({minimap2!r}); "
              "set $MINIMAP2_BIN", file=sys.stderr)
        return 2
    if not args.units.is_file():
        print(f"error: {args.units} missing -- run `python3 -m src.parse_bed` first",
              file=sys.stderr)
        return 2

    rows = read_units(args.units)
    targets = pick_targets(rows, args.want, args.tag)
    if not targets:
        print("error: no reverse ('-') units found -- nothing to validate",
              file=sys.stderr)
        return 1
    args.work.mkdir(parents=True, exist_ok=True)

    print(f"reverse-strand round trip: {len(targets)} '-' unit(s) from "
          f"{len({t['tag'] for t in targets})} haplotype(s)")
    print(f"  minimap2 {minimap2} -x {args.preset} vs {config.ANDRO_REFERENCE.name}")
    print(f"  samtools {samtools}\n")

    results: list[dict[str, str]] = []
    failures = 0
    for index, unit in enumerate(targets, start=1):
        tag, contig = unit["tag"], unit["contig"]
        start, end = int(unit["start"]), int(unit["end"])
        contig_len = int(unit["contig_len"] or 0)
        fasta = assembly_path(tag)

        stem = f"{tag}.unit{unit['unit_index']}"
        slice_fa = args.work / f"{stem}.fa"
        paf = args.work / f"{stem}.paf"
        region_start, region_end = slice_fasta(
            fasta, contig, start, end, contig_len, samtools, slice_fa)
        hit = align_to_rot(slice_fa, minimap2, args.preset, paf)
        lift_status, lift_detail = reverse_lift_check(
            unit, config.BED_DIR / f"{tag}.rev.bed")

        strand_ok = hit.get("strand") == "-"
        length = hit.get("alen", 0)
        len_ok = abs(length - config.CANONICAL_UNIT_LEN) <= LEN_TOLERANCE
        identity = (hit.get("nmatch", 0) / length) if length else 0.0
        passed = bool(hit) and strand_ok and len_ok and lift_status == "ok"
        failures += 0 if passed else 1

        print(f"[{index}/{len(targets)}] {tag}  array {unit['array_id']} unit "
              f"{unit['unit_index']}  strand {unit['strand']}")
        print(f"    lift   : {lift_status}  {lift_detail}")
        print(f"    slice  : {contig}:{region_start:,}-{region_end:,} "
              f"({region_end - region_start + 1:,} bp) -> {slice_fa.name}")
        print(f"    align  : strand {hit.get('strand', '?')} "
              f"block {length:,} bp ({length / 1000:.2f} kb), "
              f"identity {identity:.1%}, MAPQ {hit.get('mapq', 0)}")
        note = "" if len_ok else (f"  (block differs from 44,838 bp by "
                                  f">{LEN_TOLERANCE:.0f} bp)")
        print(f"    verdict: {'PASS' if passed else 'FAIL'}{note}\n")
        results.append(
            {
                "tag": tag,
                "superpopulation": unit["superpopulation"],
                "contig": contig,
                "array_id": unit["array_id"],
                "unit_index": unit["unit_index"],
                "unit_len": unit["unit_len"],
                "contig_start": str(start),
                "contig_end": str(end),
                "window_id": unit["window_id"],
                "lift_check": lift_status,
                "slice_region": f"{contig}:{region_start}-{region_end}",
                "aln_strand": hit.get("strand", ""),
                "aln_block_bp": str(length),
                "aln_identity": f"{identity:.4f}",
                "aln_mapq": str(hit.get("mapq", "")),
                "verdict": "PASS" if passed else "FAIL",
            }
        )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(results[0]), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    print(f"wrote {args.out}")
    print(f"{len(results) - failures}/{len(results)} passed")
    return 0 if failures == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
