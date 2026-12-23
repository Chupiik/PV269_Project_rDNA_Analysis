#!/usr/bin/env python3
"""Parse the Stage 2 ``andro`` BED files into one per-unit table (Stage 3, step 1).

Inputs (all produced by ``scripts/02_andro_array.pbs``)
------------------------------------------------------
``results/bed/<tag>.fwd.bed``
    ``andro`` on the rDNA-positive windows as-is -> ``strand = "+"``.
``results/bed/<tag>.rev.bed``
    ``andro`` on the **reverse-complemented** windows -> ``strand = "-"``
    (may be **absent**: that means zero reverse units -- Rule 4 in ``src.coords``).
``results/bed/<tag>.done``
    The marker written by the job; authoritative for ``fwd_units``/``rev_units``.

Output
------
``results/tables/units_master.tsv`` -- one row per repeat unit, with

* full-contig 0-based coordinates (Rule 3: ``coords.window_bed_to_contig``),
* the estimated tandem repeat length from consecutive ``45S`` anchor starts
  (Rule 2b: ``coords.anchor_spacings`` -- never ``RDNA`` start spacing, which is
  wrong for the reverse-complement pass),
* ``array_id`` from ``coords.split_arrays`` (one id per tandem array on a contig),
* the sample metadata joined from ``results/qc/manifest.tsv``,
* ``length_shifted`` = ``abs(unit_len - 44_838) > 1_000`` bp.

Why the ``45S`` anchors
-----------------------
``andro`` truncates the internal ``RDNA`` intervals at the end of ``45S`` and only
the *array edge of the annotated frame* reaches through the IGS, so
``end - start`` is trustworthy for that single row and nothing else.  The ``45S``
interval is precisely bounded in both orientations, so consecutive ``45S`` starts
give the real repeat length regardless of strand (see ``src.coords`` Rule 2/2b).

Usage
-----
    python3 -m src.parse_bed                     # all 462 haplotypes
    python3 -m src.parse_bed --limit 5           # quick look, no file written
    python3 -m src.parse_bed --tags HG005_hap1   # one or more tags
"""

from __future__ import annotations

import argparse
import csv
import sys
import time
from dataclasses import dataclass
from pathlib import Path

if __package__ in (None, ""):  # allow `python3 src/parse_bed.py`
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from src import build_batch_tasks, coords, config  # type: ignore[no-redef]
    from src.fasta_utils import read_fai_lengths  # type: ignore[no-redef]
else:
    from . import build_batch_tasks, coords, config
    from .fasta_utils import read_fai_lengths

#: Columns of ``results/tables/units_master.tsv`` (order is part of the contract).
UNIT_COLUMNS = [
    "run_id",
    "sample_id",
    "hap",
    "tag",
    "cohort",
    "superpopulation",
    "population_abbreviation",
    "sex",
    "phasing",
    "assembly_method",
    "contig",
    "contig_len",
    "window_id",
    "strand",
    "array_id",
    "unit_index",
    "start",
    "end",
    "rdna_len",
    "anchor_start",
    "anchor_end",
    "anchor_len",
    "unit_len",
    "len_method",
    "len_reliable",
    "dev_from_canonical",
    "length_shifted",
]

#: Default output path.
DEFAULT_OUT = config.TABLES_DIR / "units_master.tsv"


@dataclass(frozen=True)
class RawUnit:
    """One ``RDNA`` row with its ``45S`` mate, still in window-local coordinates."""

    window_id: str
    contig: str
    start: int          # window-local RDNA start
    end: int            # window-local RDNA end
    anchor_start: int   # window-local 45S start
    anchor_end: int     # window-local 45S end


def read_bed(path: Path) -> dict[str, dict[str, list[tuple[int, int]]]]:
    """Group the ``RDNA`` and ``45S`` rows of a BED file by window.

    Returns ``{window_id: {"RDNA": [(start, end), ...], "45S": [...]}}`` in file
    order.  Only the two features Stage 3 needs are kept.
    """
    groups: dict[str, dict[str, list[tuple[int, int]]]] = {}
    if not path.is_file() or path.stat().st_size == 0:
        return groups                      # Rule 4: absent/empty == zero units
    with open(path) as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4:
                continue                   # blank line or truncated record
            feature = fields[3]
            if feature not in (config.UNIT_FEATURE, "45S"):
                continue
            bucket = groups.setdefault(fields[0], {"RDNA": [], "45S": []})
            bucket[feature].append((int(fields[1]), int(fields[2])))
    return groups


def pair_units(window_id: str, bucket: dict[str, list[tuple[int, int]]]) -> list[RawUnit]:
    """Pair every ``RDNA`` row with the ``45S`` interval it contains.

    ``andro`` writes one ``RDNA`` row and one ``45S`` row per repeat unit, and the
    ``45S`` interval always lies inside its ``RDNA`` interval.  Pairing therefore
    works on start-sorted order (monotone in both frames) and is verified by
    containment, which catches a corrupt or mixed-up BED instead of silently
    producing nonsense lengths.
    """
    rdna = sorted(bucket["RDNA"])
    anchors = sorted(bucket["45S"])
    if len(rdna) != len(anchors):
        raise ValueError(
            f"{window_id}: {len(rdna)} RDNA rows but {len(anchors)} 45S rows "
            "(expected one 45S per RDNA unit)"
        )
    contig = coords.parse_window_name(window_id).contig
    units: list[RawUnit] = []
    for (r_start, r_end), (a_start, a_end) in zip(rdna, anchors):
        if not (r_start <= a_start <= a_end <= r_end):
            raise ValueError(
                f"{window_id}: 45S {a_start}-{a_end} is not inside RDNA "
                f"{r_start}-{r_end}"
            )
        units.append(RawUnit(window_id, contig, r_start, r_end, a_start, a_end))
    return units


def read_metadata(manifest: Path | None = None) -> dict[str, dict[str, str]]:
    """``{tag: manifest row}`` for the metadata join (Stage 4 stratifies on these)."""
    manifest = manifest or (config.QC_DIR / "manifest.tsv")
    rows = build_batch_tasks.read_manifest(manifest)
    return {
        f"{row['sample_id'].strip()}_{row['hap'].strip()}": row
        for row in rows
        if (row.get("include_in_analysis") or "").strip() == "True"
    }


def contig_lengths(fasta_path: str) -> dict[str, int]:
    """Contig lengths from the assembly ``.fai`` next to the bgzf FASTA."""
    fai = Path(f"{fasta_path}.fai")
    return read_fai_lengths(fai) if fai.is_file() else {}


def haplotype_units(
    tag: str,
    meta: dict[str, str],
    lengths: dict[str, int],
    run_id: str,
) -> list[dict[str, str]]:
    """Build the per-unit rows of one haplotype (both strands, Rules 2b + 3)."""
    rows: list[dict[str, str]] = []
    for strand, suffix in (("+", "fwd"), ("-", "rev")):
        bed = config.BED_DIR / f"{tag}.{suffix}.bed"
        groups = read_bed(bed)
        if not groups and strand == "-":
            continue                       # Rule 4: absent .rev.bed == 0 units
        raw: list[RawUnit] = []
        for window_id, bucket in groups.items():
            raw.extend(pair_units(window_id, bucket))

        by_contig: dict[str, list[tuple[str, int, int, int, int]]] = {}
        for unit in raw:
            contig_len = lengths.get(unit.contig)
            start, end = coords.window_bed_to_contig(
                unit.window_id, unit.start, unit.end, strand, contig_len=contig_len)
            a_start, a_end = coords.window_bed_to_contig(
                unit.window_id, unit.anchor_start, unit.anchor_end, strand,
                contig_len=contig_len)
            by_contig.setdefault(unit.contig, []).append(
                (unit.window_id, start, end, a_start, a_end))

        for contig, items in by_contig.items():
            items.sort(key=lambda r: (r[1], r[2]))
            array_ids = coords.split_arrays([r[1] for r in items], [r[2] for r in items])
            for array_index in sorted(set(array_ids)):
                members = [it for it, aid in zip(items, array_ids) if aid == array_index]
                members.sort(key=lambda r: r[3])          # by 45S anchor start
                spacings = coords.anchor_spacings([m[3] for m in members])
                for position, (window_id, start, end, a_start, a_end) in enumerate(members):
                    if position < len(spacings):
                        length, method = spacings[position], "next_start"
                    else:
                        length, method = end - start, "end_minus_start"
                    # Rule 2: `end - start` only mirrors the true length for the
                    # edge unit of the pass that produced it -> valid for "+",
                    # truncated for the highest-start unit of a "-" pass.
                    reliable = method == "next_start" or strand == "+"
                    deviation = length - config.CANONICAL_UNIT_LEN
                    rows.append(
                        {
                            "run_id": run_id,
                            "sample_id": meta.get("sample_id", ""),
                            "hap": meta.get("hap", ""),
                            "tag": tag,
                            "cohort": meta.get("cohort", ""),
                            "superpopulation": meta.get("superpopulation", ""),
                            "population_abbreviation": meta.get(
                                "population_abbreviation", ""),
                            "sex": meta.get("sex", ""),
                            "phasing": meta.get("phasing", ""),
                            "assembly_method": meta.get("assembly_method", ""),
                            "contig": contig,
                            "contig_len": str(lengths.get(contig, "")),
                            "window_id": window_id,
                            "strand": strand,
                            "array_id": str(array_index),
                            "unit_index": str(position),
                            "start": str(start),
                            "end": str(end),
                            "rdna_len": str(end - start),
                            "anchor_start": str(a_start),
                            "anchor_end": str(a_end),
                            "anchor_len": str(a_end - a_start),
                            "unit_len": str(length),
                            "len_method": method,
                            "len_reliable": "True" if reliable else "False",
                            "dev_from_canonical": str(deviation),
                            "length_shifted": "True"
                            if abs(deviation) > config.CANONICAL_UNIT_TOLERANCE_BP
                            else "False",
                        }
                    )
    return physical_arrays(rows)


def physical_arrays(rows):
    """Assign strand-independent IDs and local indices after coordinate conversion.

    Keep pass-specific estimates for homogeneous arrays. Spacing across a
    change of orientation has no common anchor, so exclude mixed arrays
    from length-based inference while retaining all calls for CNV.
    """
    contigs = {}
    for row in rows:
        contigs.setdefault((row["tag"], row["contig"]), []).append(row)
    result = []
    for items in contigs.values():
        items.sort(key=lambda r: (int(r["start"]), int(r["end"]), r["strand"]))
        ids = coords.split_arrays([int(r["start"]) for r in items],
                                  [int(r["end"]) for r in items])
        groups = {}
        for index, row in zip(ids, items):
            groups.setdefault(index, []).append(row)
        for index, group in groups.items():
            mixed = len({r["strand"] for r in group}) > 1
            for pos, row in enumerate(sorted(group, key=lambda r: int(r["anchor_start"]))):
                row.update(array_id=str(index), unit_index=str(pos))
                if mixed:
                    row.update(len_reliable="False", length_shifted="False")
                result.append(row)
    return result


def write_table(rows: list[dict[str, str]], out_path: Path) -> None:
    """Write ``units_master.tsv`` (tab-separated, header row, stable column order)."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=UNIT_COLUMNS, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def summarise(rows: list[dict[str, str]]) -> dict[str, int]:
    """Cohort-level counters for the printed summary."""
    stats = {
        "units": len(rows),
        "fwd": 0, "rev": 0,
        "reliable": 0, "unreliable": 0,
        "canonical": 0, "shifted": 0,
        "arrays": 0, "contigs": 0, "haplotypes": 0,
        "unit_bp": 0,
    }
    arrays: set[tuple[str, str, str, str]] = set()
    contigs: set[tuple[str, str]] = set()
    tags: set[str] = set()
    for row in rows:
        stats["fwd" if row["strand"] == "+" else "rev"] += 1
        stats["unit_bp"] += int(row["unit_len"])
        reliable = row["len_reliable"] == "True"
        stats["reliable" if reliable else "unreliable"] += 1
        if reliable:
            stats["shifted" if row["length_shifted"] == "True" else "canonical"] += 1
        arrays.add((row["tag"], row["contig"], row["array_id"]))
        contigs.add((row["tag"], row["contig"]))
        tags.add(row["tag"])
    stats["arrays"] = len(arrays)
    stats["contigs"] = len(contigs)
    stats["haplotypes"] = len(tags)
    return stats


def format_summary(stats: dict[str, int], missing: list[str], mismatched: list[str]) -> str:
    """Human-readable cohort summary printed after ``python3 -m src.parse_bed``."""
    total_checked = stats["canonical"] + stats["shifted"]
    canonical_pct = (100 * stats["canonical"] / total_checked) if total_checked else 0.0
    lines = [
        "Stage 3 / units_master.tsv",
        f"  haplotypes with units : {stats['haplotypes']:>6}",
        f"  tandem arrays         : {stats['arrays']:>6}",
        f"  rDNA contigs          : {stats['contigs']:>6}",
        f"  repeat units (total)  : {stats['units']:>6}"
        f"   (+ {stats['fwd']} / - {stats['rev']})",
        f"  units with reliable   : {stats['reliable']:>6}"
        f"   (excluded: {stats['unreliable']})",
        f"  canonical (|d| <= 1kb): {stats['canonical']:>6}  ({canonical_pct:.1f} %)",
        f"  length-shifted        : {stats['shifted']:>6}",
        f"  summed unit length    : {stats['unit_bp'] / 1e6:>6.1f} Mb",
    ]
    if missing:
        shown = ", ".join(missing[:10]) + (" ..." if len(missing) > 10 else "")
        lines.append(f"  WARNING no .done marker: {len(missing)} task(s): {shown}")
    if mismatched:
        shown = ", ".join(mismatched[:10]) + (" ..." if len(mismatched) > 10 else "")
        lines.append(f"  WARNING marker/BED unit mismatch: {len(mismatched)}: {shown}")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT,
                        help=f"output TSV (default: {DEFAULT_OUT})")
    parser.add_argument("--limit", type=int, default=0,
                        help="only the first N tasks (implies no --out write)")
    parser.add_argument("--tags", nargs="*", default=None,
                        help="restrict to these tags (e.g. HG005_hap1)")
    parser.add_argument("--quiet", action="store_true", help="no progress lines")
    args = parser.parse_args(argv)

    started = time.time()
    run_id = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime(started))
    metadata = read_metadata()
    tags = sorted(metadata)
    if args.tags:
        tags = [t for t in tags if t in set(args.tags)]
    if args.limit:
        tags = tags[: args.limit]
    write_output = bool(args.out) and not args.limit

    rows: list[dict[str, str]] = []
    missing: list[str] = []
    mismatched: list[str] = []
    for index, tag in enumerate(tags, start=1):
        marker = build_batch_tasks.read_marker(tag)
        if marker is None or marker["tag"] != tag or marker["task_exit"] != "0":
            missing.append(tag)
            continue
        meta = metadata[tag]
        lengths = contig_lengths(meta["path"])
        tag_rows = haplotype_units(tag, meta, lengths, run_id)
        rows.extend(tag_rows)
        counts = {"+": 0, "-": 0}
        for row in tag_rows:
            counts[row["strand"]] += 1
        if (counts["+"] != int(marker["fwd_units"] or 0)
                or counts["-"] != int(marker["rev_units"] or 0)):
            mismatched.append(
                f"{tag}(marker {marker['fwd_units']}/{marker['rev_units']} vs "
                f"parsed {counts['+']}/{counts['-']})"
            )
        if not args.quiet and index % 50 == 0:
            print(f"  ... {index}/{len(tags)} haplotypes, {len(rows)} units", flush=True)

    stats = summarise(rows)
    print(format_summary(stats, missing, mismatched))

    if missing or mismatched:
        print("Incomplete or inconsistent BED inputs. Refusing to publish", file=sys.stderr)
        return 1
    if write_output and rows:
        write_table(rows, args.out)
        print(f"  written               : {args.out}")
        sidecar = Path(f"{args.out}.cmd")
        sidecar.write_text(
            f"run_id\t{run_id}\n"
            f"command\t{' '.join(sys.argv)}\n"
            f"haplotypes\t{stats['haplotypes']}\n"
            f"units\t{stats['units']}\n"
            f"seconds\t{time.time() - started:.1f}\n"
        )
        print(f"  provenance            : {sidecar}")
    elif not rows:
        print("  nothing written (no units parsed)", file=sys.stderr)
        return 1
    print(f"  elapsed               : {time.time() - started:.1f} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
