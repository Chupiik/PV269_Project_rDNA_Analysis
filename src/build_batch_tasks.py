#!/usr/bin/env python3
"""Build the Stage 2 task table: one indexed row per analysis haplotype.

``results/qc/manifest.tsv`` is the master inventory (466 rows: 462 analysis
haplotypes + 4 reference genomes).  A PBS job array, however, needs a compact,
**densely indexed** task list: ``$PBS_ARRAY_INDEX`` must map 1:1 onto a row.
This module writes exactly that:

    results/qc/batch_tasks.tsv

    task_id  sample_id  hap  tag  path  cohort  superpopulation
    population_abbreviation  size_gb  total_bp  n_contigs

``task_id`` is sequential ``1..462`` in ``manifest.array_index`` order, so
``#PBS -J 1-462`` covers every haplotype exactly once.  ``tag`` is
``{sample_id}_{hap}`` and names every output file of a task
(``results/bed/{tag}.fwd.bed``, ``.rev.bed``, ``.done``).

The ``.done`` marker contract (written by ``scripts/02_andro_array.pbs``)
-----------------------------------------------------------------------
One header line plus one data line, tab-separated::

    tag sample_id hap task_id fwd_units rev_units total_units
    n_windows window_bp fwd_bed_bytes rev_bed_bytes task_exit job_id completed_utc

Aggregating all markers is then a one-liner (skip each file's header)::

    awk -F'\t' 'FNR==1{next} {print}' results/bed/*.done

An **absent** ``.rev.bed`` next to a valid ``.fwd.bed`` with ``task_exit=0``
means ``rev_units = 0`` (``publish()`` skips 0-byte files, and ``andro`` exits 0
when it finds no unit) -- see ``src.coords`` Rule 4.  A missing ``.done`` means
the task has not finished and will be retried by the next array submission.

Usage
-----
    python3 -m src.build_batch_tasks                 # write the task table
    python3 -m src.build_batch_tasks --status        # done / pending / failed
    python3 -m src.build_batch_tasks --lookup 17     # print one task row
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

if __package__ in (None, ""):  # allow `python3 src/build_batch_tasks.py`
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from src import config  # type: ignore[no-redef]
else:
    from . import config

#: Columns of ``results/qc/batch_tasks.tsv`` (order is part of the contract).
COLUMNS = [
    "task_id",
    "sample_id",
    "hap",
    "tag",
    "path",
    "cohort",
    "superpopulation",
    "population_abbreviation",
    "size_gb",
    "total_bp",
    "n_contigs",
]

#: Columns of a ``results/bed/<tag>.done`` marker (order is part of the contract).
MARKER_COLUMNS = [
    "tag",
    "sample_id",
    "hap",
    "task_id",
    "fwd_units",
    "rev_units",
    "total_units",
    "n_windows",
    "window_bp",
    "fwd_bed_bytes",
    "rev_bed_bytes",
    "task_exit",
    "job_id",
    "completed_utc",
]

#: Default location of the generated task table.
DEFAULT_OUT = config.QC_DIR / "batch_tasks.tsv"


def read_manifest(path: Path | None = None) -> list[dict[str, str]]:
    """Read ``manifest.tsv`` into a list of dicts (one per haplotype/reference)."""
    path = path or (config.QC_DIR / "manifest.tsv")
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def build_tasks(rows: list[dict[str, str]]) -> tuple[list[dict[str, str]], list[str]]:
    """Manifest rows -> dense ``task_id`` table for ``#PBS -J 1-N``.

    Returns the task rows plus a list of integrity problems.
    """
    problems: list[str] = []
    analysis = [r for r in rows if (r.get("include_in_analysis") or "").strip() == "True"]
    if not analysis:
        problems.append("manifest has no rows with include_in_analysis=True")

    # manifest.array_index is authoritative and unique per analysis haplotype
    try:
        analysis.sort(key=lambda r: int(r["array_index"]))
    except (KeyError, ValueError) as exc:
        problems.append(f"manifest array_index is not an integer: {exc}")
        analysis.sort(key=lambda r: (r.get("sample_id", ""), r.get("hap", "")))

    tasks: list[dict[str, str]] = []
    seen_tags: dict[str, int] = {}
    for task_id, row in enumerate(analysis, start=1):
        sample = row["sample_id"].strip()
        hap = row["hap"].strip()
        tag = f"{sample}_{hap}"
        if tag in seen_tags:
            problems.append(f"duplicate tag {tag!r} (task {seen_tags[tag]} and {task_id})")
        seen_tags[tag] = task_id
        if hap not in ("hap1", "hap2"):
            problems.append(f"task {task_id} ({tag}): unexpected hap label {hap!r}")
        path = Path(row["path"])
        if not path.is_file():
            problems.append(f"task {task_id} ({tag}): FASTA missing: {path}")
        tasks.append(
            {
                "task_id": str(task_id),
                "sample_id": sample,
                "hap": hap,
                "tag": tag,
                "path": str(path),
                "cohort": row.get("cohort", ""),
                "superpopulation": row.get("superpopulation", ""),
                "population_abbreviation": row.get("population_abbreviation", ""),
                "size_gb": row.get("size_gb", ""),
                "total_bp": row.get("total_bp", ""),
                "n_contigs": row.get("n_contigs", ""),
            }
        )
    return tasks, problems


def write_tasks(tasks: list[dict[str, str]], out_path: Path = DEFAULT_OUT) -> None:
    """Write the task table (tab-separated, header row, stable column order)."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for task in tasks:
            writer.writerow({column: task.get(column, "") for column in COLUMNS})


def marker_path(tag: str) -> Path:
    """Path of the ``.done`` marker of one task."""
    return config.BED_DIR / f"{tag}.done"


def read_marker(tag: str) -> dict[str, str] | None:
    """Read ``results/bed/<tag>.done``; ``None`` if it is absent or malformed."""
    path = marker_path(tag)
    if not path.is_file() or path.stat().st_size == 0:
        return None
    lines = [line for line in path.read_text().splitlines() if line.strip()]
    if len(lines) < 2:
        return None
    values = lines[-1].split("\t")
    if len(values) != len(MARKER_COLUMNS):
        return None
    return dict(zip(MARKER_COLUMNS, values))


def status_report(tasks: list[dict[str, str]]) -> str:
    """Human-readable progress of Stage 2 (done / pending / failed)."""
    done = pending = failed = 0
    fwd_units = rev_units = 0
    failed_tags: list[str] = []
    for task in tasks:
        marker = read_marker(task["tag"])
        if marker is None:
            pending += 1
            if (config.QC_DIR / "batch" / f"{task['tag']}.failed").is_file():
                failed += 1
                failed_tags.append(task["tag"])
            continue
        done += 1
        fwd_units += int(marker["fwd_units"] or 0)
        rev_units += int(marker["rev_units"] or 0)

    lines = [
        f"Stage 2 tasks             : {len(tasks)}",
        f"  done  (.done marker)    : {done}",
        f"  pending (no marker)     : {pending}  (failed markers: {failed})",
        f"  units so far            : forward {fwd_units} / reverse {rev_units}",
    ]
    if failed_tags:
        shown = ", ".join(failed_tags[:10]) + (" ..." if len(failed_tags) > 10 else "")
        lines.append(f"  failed tags             : {shown}")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--out", type=Path, default=DEFAULT_OUT, help=f"output TSV (default: {DEFAULT_OUT})"
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=config.QC_DIR / "manifest.tsv",
        help="input manifest (default: results/qc/manifest.tsv)",
    )
    parser.add_argument(
        "--lookup", metavar="TASK_ID", help="print the TSV row for TASK_ID and exit"
    )
    parser.add_argument(
        "--status", action="store_true", help="report done/pending/failed tasks and exit"
    )
    args = parser.parse_args(argv)

    rows = read_manifest(args.manifest)
    tasks, problems = build_tasks(rows)

    if args.lookup:
        for task in tasks:
            if task["task_id"] == str(args.lookup):
                print("\t".join(task[column] for column in COLUMNS))
                return 0
        print(f"error: task {args.lookup} not in 1..{len(tasks)}", file=sys.stderr)
        return 1

    if args.status:
        print(status_report(tasks))
        return 0

    write_tasks(tasks, args.out)
    print(f"manifest rows          : {len(rows)}")
    print(f"analysis haplotypes    : {len(tasks)}  -> task_id 1..{len(tasks)}")
    print(
        "input size             : "
        f"{sum(float(t['size_gb'] or 0) for t in tasks):.1f} GB compressed"
    )
    print(f"written                : {args.out}")
    if problems:
        print(f"\nINTEGRITY PROBLEMS ({len(problems)}):", file=sys.stderr)
        for message in problems:
            print(f"  - {message}", file=sys.stderr)
        return 1
    print("integrity              : OK (unique tags, every FASTA present)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

