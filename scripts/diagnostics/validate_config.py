#!/usr/bin/env python3
"""Validate ``src/config.py`` against the real HPRC metadata (read-only).

Checks, and fails loudly if any of them breaks:
  1. every ``population_abbreviation`` in the sample metadata maps to a
     superpopulation (or is an explicitly recognised 'N/A'-style value);
  2. ``andro`` resolves to an executable and reports version 0.3;
  3. the bundled KY962518-ROT reference is exactly CANONICAL_UNIT_LEN bp;
  4. the T2T-CHM13 reference file exists;
  5. every haplotype FASTA referenced by the metadata exists on disk
     (file-count cross-check only -- no FASTA content is read).

Run on the login node:
    OPENBLAS_NUM_THREADS=1 python3 scripts/diagnostics/validate_config.py
"""

from __future__ import annotations

import csv
import subprocess
import sys
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_DIR))

from src import config  # noqa: E402

failures: list[str] = []


def check(condition: bool, message: str) -> None:
    status = "OK  " if condition else "FAIL"
    print(f"[{status}] {message}")
    if not condition:
        failures.append(message)


def check_populations() -> None:
    """1. Population vocabulary completeness."""
    seen: set[str] = set()
    with open(config.SAMPLE_METADATA, newline="") as fh:
        for row in csv.DictReader(fh):
            seen.add((row.get("population_abbreviation") or "").strip())

    unmapped = sorted(
        p for p in seen
        if p not in config.UNASSIGNED_POPULATIONS and config.superpopulation(p) == "unassigned"
    )
    check(not unmapped, f"all {len(seen)} population abbreviations map to a superpopulation"
                        + (f" (unmapped: {unmapped})" if unmapped else ""))

    counts: dict[str, int] = {}
    for pop in seen:
        label = config.superpopulation(pop)
        counts[label] = counts.get(label, 0) + 1
    print(f"       superpopulations covered: {dict(sorted(counts.items()))}")


def check_andro() -> None:
    """2. andro binary + version."""
    binary = Path(config.ANDRO_BIN)
    check(binary.is_file(), f"andro binary exists at {config.ANDRO_BIN}")
    if not binary.is_file():
        return
    try:
        out = subprocess.run([str(binary), "--version"], capture_output=True,
                             text=True, timeout=120)
        version = (out.stdout or out.stderr).strip()
    except Exception as exc:  # pragma: no cover - defensive
        check(False, f"andro --version failed: {exc}")
        return
    check("0.3" in version, f"andro version is 0.3 (got: {version!r})")


def check_reference() -> None:
    """3. Bundled andro reference length."""
    ref = config.ANDRO_REFERENCE
    check(ref.is_file(), f"andro bundled reference exists ({ref})")
    if not ref.is_file():
        return
    length = sum(len(line.strip()) for line in ref.read_text().splitlines()
                 if not line.startswith(">"))
    check(length == config.CANONICAL_UNIT_LEN,
          f"reference is {config.CANONICAL_UNIT_LEN} bp (got {length})")


def check_chm13() -> None:
    """4. T2T-CHM13 reference availability."""
    check(config.CHM13_FASTA.is_file(), f"T2T-CHM13 reference exists ({config.CHM13_FASTA.name})")


def check_assemblies() -> None:
    """5. Metadata <-> filesystem consistency (counts only, no FASTA reads).

    The ``assembly_name`` column is sometimes truncated (e.g. ``HG06807_pat_v1``
    for ``HG06807_pat_v1.0.genbank.fa.gz``), so existence is verified against the
    basename of the S3 ``assembly`` URL, which is always the real file name.
    """
    rows: list[dict[str, str]] = []
    with open(config.ASSEMBLIES_INDEX, newline="") as fh:
        rows = list(csv.DictReader(fh))
    check(bool(rows), f"assemblies_index.csv parsed ({len(rows)} rows)")

    expected: dict[str, str] = {}
    for row in rows:
        tail = (row.get("assembly") or "").split("/")[-1].strip()
        if not tail:
            tail = (row.get("assembly_name") or "").strip() + ".fa.gz"
        expected[tail] = row.get("assembly_name", "")

    on_disk = {p.name for p in config.ASSEMBLY_DIR.glob("*.fa.gz")}
    missing = sorted(set(expected) - on_disk)
    check(not missing,
          f"all {len(expected)} metadata assemblies present in {config.ASSEMBLY_DIR.name}/"
          + (f" (missing {len(missing)}: {missing[:5]})" if missing else ""))
    print(f"       metadata rows: {len(rows)} | unique files expected: {len(expected)} "
          f"| *.fa.gz on disk: {len(on_disk)}")


def check_haplotype_cohorts() -> None:
    """6. Unified haplotype labelling: hap1==pat, hap2==mat, cohorts disjoint."""
    with open(config.ASSEMBLIES_INDEX, newline="") as fh:
        rows = list(csv.DictReader(fh))

    token_of: dict[str, set[str]] = {}
    nonstandard: list[str] = []
    for row in rows:
        name = (row.get("assembly_name") or "").strip()
        parts = name.split("_")
        if len(parts) < 2 or parts[1].lower() not in {"hap1", "hap2", "pat", "mat"}:
            nonstandard.append(name)
            continue
        sample = row.get("sample_id", "").strip()
        token_of.setdefault(sample, set()).add(parts[1].lower())

    unexpected = sorted({n for n in nonstandard if n[:2] in {"HG", "NA"}})
    check(not unexpected,
          "every HG/NA sample carries a recognised haplotype token"
          + (f" (unexpected: {unexpected[:5]})" if unexpected else ""))
    print(f"       non-cohort rows treated as references/edge cases: {len(set(nonstandard))} "
          f"-> {sorted(set(nonstandard))[:6]}")

    hap_style = {s for s, t in token_of.items() if t & {"hap1", "hap2"}}
    pat_style = {s for s, t in token_of.items() if t & {"pat", "mat"}}
    check(not (hap_style & pat_style),
          f"the two naming cohorts are disjoint (hap-style {len(hap_style)}, "
          f"pat/mat-style {len(pat_style)})")
    check(len(hap_style) == 104 and len(pat_style) == 127,
          f"cohort sizes match the filesystem inventory (104 / 127); got "
          f"{len(hap_style)} / {len(pat_style)}")

    # Every sample must have exactly two haplotype labels.
    incomplete = sorted({s for s, t in token_of.items() if len(t) < 2})
    check(not incomplete, "every sample has two distinct haplotype tokens"
                          + (f" (incomplete: {incomplete[:5]})" if incomplete else ""))


def check_bed_schema_fixture() -> None:
    """6. Optional: the smoke-test BED fixture, if present, has 9 columns per row."""
    fixture = config.QC_DIR / "andro_smoke" / "ref_x1.bed"
    if not fixture.is_file():
        print("[SKIP] no smoke-test BED fixture yet (run scripts/diagnostics/andro_smoke.sh)")
        return
    widths = set()
    with open(fixture) as fh:
        for line in fh:
            if line.strip():
                widths.add(len(line.rstrip("\n").split("\t")))
    check(widths == {9}, f"BED fixture has 9 columns per row (got {sorted(widths)})")


def main() -> int:
    print("=" * 78)
    print("validate_config.py -- src/config.py vs. live MetaCentrum environment")
    print("=" * 78)
    check_populations()
    check_andro()
    check_reference()
    check_chm13()
    check_assemblies()
    check_haplotype_cohorts()
    check_bed_schema_fixture()
    print("-" * 78)
    if failures:
        print(f"RESULT: {len(failures)} check(s) FAILED")
        for item in failures:
            print(f"  - {item}")
        return 1
    print("RESULT: all checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
