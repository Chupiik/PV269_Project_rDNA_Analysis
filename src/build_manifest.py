#!/usr/bin/env python3
"""Build the haplotype manifest that drives the whole pipeline.

Joins the two HPRC metadata tables with the on-disk assemblies and emits a
single tidy TSV (``results/qc/manifest.tsv``) that Stage 2 job arrays and every
downstream analysis read instead of re-parsing metadata.

What it resolves
----------------
* **Real filenames.** ``assemblies_index.csv.assembly_name`` is truncated for 4
  rows (e.g. ``HG06807_pat_v1`` -> ``HG06807_pat_v1.0.genbank.fa.gz``), so the
  name is taken from ``basename(assembly)`` (the S3 URL tail) instead.
* **Unified haplotype labels.** ``hap1 == pat`` and ``hap2 == mat``; the mapping
  is *verified per file* from the first contig name in the ``.fai``
  (``SAMPLE#1#ACCESSION`` -> 1), so no file can be silently mislabelled.
* **Analysis cohort.** 462 haplotype FASTAs from 231 HPRC samples. The 4
  non-cohort/reference rows (HG002 PanSN pat/mat, GRCh38, CHM13) are kept in the
  manifest but flagged ``include_in_analysis = False``.
* **Ancestry.** ``population_abbreviation`` -> ``AFR/AMR/EAS/EUR/SAS`` (or
  ``unassigned``) via :mod:`src.config`.
* **Array index.** A stable ``array_index`` (1..462) for ``qsub -t`` tasks.

No FASTA is ever opened: only ``stat()`` and the tiny ``.fai`` indexes.

Usage
-----
    python3 -m src.build_manifest                        # write manifest.tsv
    python3 -m src.build_manifest --pilot HG00097 hap1   # show one row
    python3 -m src.build_manifest --lookup HG00097 hap1  # print its FASTA path
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

if __package__ in (None, ""):  # allow `python3 src/build_manifest.py`
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from src import config  # type: ignore[no-redef]
else:
    from . import config

COLUMNS = [
    "sample_id",
    "hap",
    "include_in_analysis",
    "cohort",
    "array_index",
    "filename",
    "path",
    "size_bytes",
    "size_gb",
    "fai_hap_token",
    "n_contigs",
    "total_bp",
    "phasing",
    "assembly_method",
    "source",
    "project",
    "population_abbreviation",
    "superpopulation",
    "sex",
]

#: Filename token -> unified haplotype label.
TOKEN_TO_HAP = {"hap1": "hap1", "pat": "hap1", "hap2": "hap2", "mat": "hap2"}


def _fai_info(fai_path: Path) -> tuple[str, int, int]:
    """Return ``(first_contig_hap_token, n_contigs, total_bp)`` from a .fai."""
    token, n, total = "", 0, 0
    if not fai_path.is_file():
        return token, n, total
    with open(fai_path) as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                continue
            if n == 0 and "#" in fields[0]:
                parts = fields[0].split("#")
                if len(parts) >= 2:
                    token = parts[1]
            n += 1
            total += int(fields[1])
    return token, n, total


def load_sample_metadata() -> dict[str, dict[str, str]]:
    """``sample_id -> metadata row`` from the HPRC release-2 sample table."""
    with open(config.SAMPLE_METADATA, newline="") as fh:
        return {row["sample_id"].strip(): row for row in csv.DictReader(fh)}


def build_rows() -> tuple[list[dict[str, str]], list[str]]:
    """Assemble manifest rows plus a list of integrity problem messages."""
    sample_meta = load_sample_metadata()
    problems: list[str] = []
    rows: list[dict[str, str]] = []

    with open(config.ASSEMBLIES_INDEX, newline="") as fh:
        assemblies = list(csv.DictReader(fh))

    for record in assemblies:
        sample = (record.get("sample_id") or "").strip()
        assembly_name = (record.get("assembly_name") or "").strip()

        # --- real filename: S3 URL tail, never the truncated assembly_name ---
        filename = (record.get("assembly") or "").split("/")[-1].strip()
        if not filename:
            filename = f"{assembly_name}.fa.gz"

        # --- unified haplotype label ----------------------------------------
        parts = assembly_name.split("_")
        token = parts[1].lower() if len(parts) > 1 else ""
        hap = TOKEN_TO_HAP.get(token, "")

        path = config.ASSEMBLY_DIR / filename
        size = path.stat().st_size if path.is_file() else 0
        if not size:
            problems.append(f"missing FASTA for {sample} ({filename})")

        fai_token, n_contigs, total_bp = _fai_info(Path(f"{path}.fai"))

        if hap:
            cohort = "hap_style" if token.startswith("hap") else "pat_mat_style"
            include = True
            expected = "1" if hap == "hap1" else "2"
            if fai_token and fai_token != expected:
                problems.append(
                    f"haplotype mismatch {sample} {hap}: filename token '{token}' but "
                    f".fai contig token '#{fai_token}#' (expected #{expected}#)"
                )
        else:
            cohort = "reference_or_noncohort"
            include = False

        meta = sample_meta.get(sample, {})
        pop = (meta.get("population_abbreviation") or "").strip()

        rows.append(
            {
                "sample_id": sample,
                "hap": hap,
                "include_in_analysis": "True" if include else "False",
                "cohort": cohort,
                "array_index": "",  # assigned below
                "filename": filename,
                "path": str(path),
                "size_bytes": str(size),
                "size_gb": f"{size / 1e9:.3f}",
                "fai_hap_token": fai_token,
                "n_contigs": str(n_contigs),
                "total_bp": str(total_bp),
                "phasing": (record.get("phasing") or "").strip(),
                "assembly_method": (record.get("assembly_method") or "").strip(),
                "source": (record.get("source") or "").strip(),
                "project": (meta.get("project") or "").strip(),
                "population_abbreviation": pop,
                "superpopulation": config.superpopulation(pop),
                "sex": (meta.get("sex") or "").strip(),
            }
        )

    # --- deterministic order + stable 1-based array indices -----------------
    cohort_rank = {"hap_style": 0, "pat_mat_style": 1, "reference_or_noncohort": 2}
    rows.sort(key=lambda r: (cohort_rank[r["cohort"]], r["sample_id"], r["hap"]))
    index = 0
    for row in rows:
        if row["include_in_analysis"] == "True":
            index += 1
            row["array_index"] = str(index)

    # --- duplicate detection ------------------------------------------------
    seen = Counter(
        (r["sample_id"], r["hap"]) for r in rows if r["include_in_analysis"] == "True"
    )
    for (sample, hap), count in seen.items():
        if count > 1:
            problems.append(f"duplicate analysis row for {sample} {hap} (x{count})")

    return rows, problems


def write_manifest(rows: list[dict[str, str]], out_path: Path) -> None:
    """Write the manifest TSV (tab-separated, header row, stable column order)."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({col: row.get(col, "") for col in COLUMNS})


def summarise(rows: list[dict[str, str]]) -> str:
    """Human-readable summary of the manifest (counts, sizes, ancestry)."""
    analysis = [r for r in rows if r["include_in_analysis"] == "True"]
    cohorts = Counter(r["cohort"] for r in rows)
    superpops = Counter(r["superpopulation"] for r in analysis)
    samples = {r["sample_id"] for r in analysis}
    total_gb = sum(float(r["size_gb"] or 0) for r in analysis)
    total_bp = sum(int(r["total_bp"] or 0) for r in analysis)

    lines = [
        f"manifest rows             : {len(rows)}",
        f"  analysis haplotype FASTAs: {len(analysis)}  ({len(samples)} samples)",
        f"  excluded (references)    : {len(rows) - len(analysis)}",
        f"cohorts                   : {dict(cohorts)}",
        f"superpopulations (analysis): {dict(sorted(superpops.items()))}",
        f"total input size          : {total_gb:.1f} GB compressed",
        f"total sequence            : {total_bp / 1e9:.2f} Gbp",
    ]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--out",
        type=Path,
        default=config.QC_DIR / "manifest.tsv",
        help="output TSV (default: results/qc/manifest.tsv)",
    )
    parser.add_argument(
        "--pilot",
        nargs=2,
        metavar=("SAMPLE", "HAP"),
        help="print one manifest row (key=value) and exit",
    )
    parser.add_argument(
        "--lookup",
        nargs=2,
        metavar=("SAMPLE", "HAP"),
        help="print only the FASTA path for SAMPLE HAP and exit (used by PBS jobs)",
    )
    args = parser.parse_args(argv)

    rows, problems = build_rows()

    if args.lookup:
        sample, hap = args.lookup
        for row in rows:
            if row["sample_id"] == sample and row["hap"] == hap:
                print(row["path"])
                return 0
        print(f"error: {sample} {hap} not found in manifest", file=sys.stderr)
        return 1

    if args.pilot:
        sample, hap = args.pilot
        for row in rows:
            if row["sample_id"] == sample and row["hap"] == hap:
                width = max(len(k) for k in COLUMNS)
                for col in COLUMNS:
                    print(f"{col:<{width}} {row[col]}")
                return 0
        print(f"error: {sample} {hap} not found in manifest", file=sys.stderr)
        return 1

    write_manifest(rows, args.out)
    print(summarise(rows))
    print(f"written: {args.out}")

    if problems:
        print(f"\nINTEGRITY PROBLEMS ({len(problems)}):", file=sys.stderr)
        for msg in problems:
            print(f"  - {msg}", file=sys.stderr)
        return 1
    print("integrity: OK (all FASTAs present, haplotype labels consistent)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
