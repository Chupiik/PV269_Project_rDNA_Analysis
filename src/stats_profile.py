#!/usr/bin/env python3
"""Stage 4A: downstream statistics for 45S rDNA copy number (RQ1) and structure (RQ2).

Pipeline position
-----------------
Stage 3 (``src/qc_and_assign.py``) produced three authoritative tables:

``results/tables/units_master.tsv``  one row per 45S repeat unit (Stage 2 lift)
``results/tables/array_qc.tsv``      one row per tandem array + ``Complete``/``Truncated``
                                     verdict, chromosome call, DJ/PJ coverage
``results/tables/cnv_summary.tsv``   copy number at the scopes ``array``,
                                     ``haplotype_chr``, ``haplotype``,
                                     ``diploid_chr``, ``diploid``

This module **reuses those columns verbatim** (no re-definition of
``Complete``/``Truncated``, no re-bucketing of CNV) and only adds statistics on
top.  The one derived quantity is the *true* diploid copy number: Stage 3 writes
its ``diploid``/``diploid_chr`` scopes **per haplotype task** (a PBS array task
sees exactly one haplotype), so ``sum(n_units)`` over those rows equals the
haploid total (50,895).  Stage 4 therefore rebuilds the diploid total by
summing the two ``haplotype`` rows of each sample, and records that provenance
in the ``notes`` column (``derived_from=haplotype``).

Research questions
------------------
RQ1  copy-number variation & assembly QC
    * haploid total CNV (all 462 haplotypes) and diploid total CNV
      (231 two-haplotype individuals);
    * ``Complete``-array copy number per acrocentric chromosome;
    * Kruskal-Wallis across HPRC superpopulations (AFR/AMR/EAS/EUR/SAS,
      ``unassigned`` excluded) and across chr13/14/15/21/22 (``Complete`` only),
      each followed by pairwise Mann-Whitney U with Benjamini-Hochberg FDR;
    * ``Complete`` vs ``Truncated`` rates by chromosome, ``assembly_method``
      (hifiasm/verkko) and ``phasing`` (trio/hic) via chi-square / Fisher.

RQ2  intra-array structural heterogeneity
    * frequency of length-shifted units (``len_reliable`` and
      ``length_shifted``), split into contractions (< 43,838 bp) vs expansions
      (> 45,838 bp);
    * strand inversions (``strand == '-'``) and arrays with mixed strands;
    * chromosome/superpopulation tests on both classes;
    * array-boundary enrichment (``unit_index == 0`` or last unit) vs interior.

Outputs
-------
``results/tables/stats_cnv.tsv``   RQ1 statistics (tidy, one test per row)
``results/tables/stats_sv.tsv``    RQ2 statistics (same schema)
``results/tables/stage4_summary.txt``  human-readable report

Usage
-----
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python3 -m src.stats_profile                # write all three outputs
    python3 -m src.stats_profile --self-test    # logic self-test, no data
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

if __package__ in (None, ""):  # allow `python3 src/stats_profile.py`
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from src import config  # type: ignore[no-redef]
else:
    from . import config

# --------------------------------------------------------------------------- #
# Inputs / outputs
# --------------------------------------------------------------------------- #
UNITS_TABLE = config.TABLES_DIR / "units_master.tsv"
ARRAY_TABLE = config.TABLES_DIR / "array_qc.tsv"
CNV_TABLE = config.TABLES_DIR / "cnv_summary.tsv"

STATS_CNV_TABLE = config.TABLES_DIR / "stats_cnv.tsv"
STATS_SV_TABLE = config.TABLES_DIR / "stats_sv.tsv"
SUMMARY_TXT = config.TABLES_DIR / "stage4_summary.txt"

#: Schema shared by ``stats_cnv.tsv`` and ``stats_sv.tsv``.  ``test ==
#: "descriptive"`` rows carry counts/medians only; every other row is a test.
STAT_COLUMNS = [
    "rq",            # RQ1 | RQ2
    "analysis",      # short analysis id, e.g. "superpopulation_cnv"
    "trait",         # value being compared/distributed
    "group_by",      # grouping variable
    "group_a",       # group label (or "all" for descriptive rows)
    "group_b",       # second group for pairwise tests, "" otherwise
    "n_a", "n_b",
    "mean_a", "median_a", "mean_b", "median_b",
    "test",          # descriptive | kruskal_wallis | mann_whitney_u | chi_square | fisher_exact
    "statistic", "df", "p_value", "p_adj_bh", "significant_bh",
    "effect",        # epsilon^2, Cliff's delta, Cramer's V, or odds ratio
    "notes",
]

#: Acrocentric chromosomes (single source of truth is ``src.config``).
ACRO = config.ACROCENTRIC_CHROMS
#: Complete-arrays-only chromosome order (no ``acrocentric_unassigned``).
ACRO_LABEL = config.UNASSIGNED_LABEL
#: Canonical repeat length and the +/- 1 kb "shifted" window derived from it.
CANON = config.CANONICAL_UNIT_LEN                 # 44,838 bp
SHIFT_MIN = CANON - config.CANONICAL_UNIT_TOLERANCE_BP   # 43,838 bp
SHIFT_MAX = CANON + config.CANONICAL_UNIT_TOLERANCE_BP   # 45,838 bp
#: Superpopulation order used in every table and figure.
SUPERPOPS = config.SUPERPOP_ORDER                 # AFR, AMR, EAS, EUR, SAS


# --------------------------------------------------------------------------- #
# Table I/O
# --------------------------------------------------------------------------- #
def read_tsv(path: Path) -> list[dict[str, str]]:
    """Read a tab-separated table into a list of dicts (strings, as written)."""
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(rows: list[dict[str, object]], columns: list[str], path: Path) -> None:
    """Write a tab-separated table with a stable column order."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def load_tables(
    units_path: Path = UNITS_TABLE,
    arrays_path: Path = ARRAY_TABLE,
    cnv_path: Path = CNV_TABLE,
) -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, str]]]:
    """Load ``units_master``, ``array_qc`` and ``cnv_summary`` (no transformation)."""
    return read_tsv(units_path), read_tsv(arrays_path), read_tsv(cnv_path)


# --------------------------------------------------------------------------- #
# Small statistical helpers
# --------------------------------------------------------------------------- #
def describe(values: list[float]) -> dict[str, float]:
    """Return n/mean/sd/median/quartiles/min/max of a numeric sample."""
    arr = np.asarray([v for v in values if v is not None and np.isfinite(v)],
                     dtype=float)
    if arr.size == 0:
        return {"n": 0, "mean": math.nan, "sd": math.nan, "median": math.nan,
                "q1": math.nan, "q3": math.nan, "min": math.nan, "max": math.nan}
    sd = float(arr.std(ddof=1)) if arr.size > 1 else 0.0
    return {
        "n": int(arr.size),
        "mean": float(arr.mean()),
        "sd": sd,
        "median": float(np.median(arr)),
        "q1": float(np.percentile(arr, 25)),
        "q3": float(np.percentile(arr, 75)),
        "min": float(arr.min()),
        "max": float(arr.max()),
    }


def wilson_ci(k: int, n: int, z: float = 1.959963985) -> tuple[float, float]:
    """Wilson score interval for a binomial proportion (``nan`` when n == 0)."""
    if n <= 0:
        return math.nan, math.nan
    p = k / n
    denom = 1.0 + z * z / n
    centre = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return max(0.0, centre - half), min(1.0, centre + half)


def bh_adjust(pvalues: list[float]) -> list[float]:
    """Benjamini-Hochberg FDR-adjusted p-values (NaNs are passed through)."""
    idx = [i for i, p in enumerate(pvalues) if p is not None and np.isfinite(p)]
    adjusted = [math.nan] * len(pvalues)
    m = len(idx)
    if m == 0:
        return adjusted
    order = sorted(idx, key=lambda i: pvalues[i])
    running = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        running = min(running, pvalues[i] * m / rank)
        adjusted[i] = min(1.0, running)
    return adjusted


def _fmt(value: object, digits: int = 4) -> str:
    """Format a float for a TSV cell (``nan`` -> empty string)."""
    if value is None:
        return ""
    if isinstance(value, float):
        if not np.isfinite(value):
            return ""
        return f"{value:.{digits}g}"
    return str(value)


class StatTable:
    """Collects statistic rows and writes them with :data:`STAT_COLUMNS`."""

    def __init__(self) -> None:
        self.rows: list[dict[str, object]] = []

    def add(self, **kwargs: object) -> None:
        """Append one row; every missing column becomes an empty cell."""
        row: dict[str, object] = {name: "" for name in STAT_COLUMNS}
        for key, value in kwargs.items():
            if key not in row:
                raise KeyError(f"unknown statistic column {key!r}")
            row[key] = value if isinstance(value, str) else _fmt(value)
        self.rows.append(row)

    def describe(self, *, rq: str, analysis: str, trait: str, group_by: str,
                 label: str, values: list[float],
                 notes: str = "") -> dict[str, float]:
        """Record a descriptive row and return the :func:`describe` dict."""
        d = describe(values)
        self.add(rq=rq, analysis=analysis, trait=trait, group_by=group_by,
                 group_a=label, n_a=d["n"], mean_a=d["mean"],
                 median_a=d["median"], test="descriptive",
                 notes=f"sd={d['sd']:.4g};q1={d['q1']:.4g};q3={d['q3']:.4g};"
                       f"min={d['min']:.4g};max={d['max']:.4g}"
                       + (f";{notes}" if notes else ""))
        return d

    def write(self, path: Path) -> int:
        write_tsv(self.rows, STAT_COLUMNS, path)
        return len(self.rows)


def groups_by(rows: list[dict[str, str]], key: str,
              value: str) -> dict[str, list[float]]:
    """Group numeric ``row[value]`` by ``row[key]``, preserving first-seen order."""
    groups: dict[str, list[float]] = {}
    for row in rows:
        label = row.get(key, "")
        try:
            groups.setdefault(label, []).append(float(row[value]))
        except (TypeError, ValueError):
            continue
    return groups


def kruskal_pairwise(
    table: StatTable,
    *,
    rq: str,
    analysis: str,
    trait: str,
    group_by: str,
    groups: dict[str, list[float]],
    order: tuple[str, ...] | None = None,
    notes: str = "",
) -> dict[str, object]:
    """Kruskal-Wallis over ``groups`` + pairwise Mann-Whitney U with BH FDR.

    Effect sizes: epsilon-squared for the omnibus test, Cliff's delta
    (``> 0`` means group A ranks higher) for the pairs.
    """
    labels = [g for g in (order or tuple(groups)) if groups.get(g)]
    data = [np.asarray(groups[g], dtype=float) for g in labels]
    total_n = sum(len(d) for d in data)
    result: dict[str, object] = {"labels": labels, "p": math.nan, "H": math.nan}
    if len(data) < 2 or total_n < 3:
        table.add(rq=rq, analysis=analysis, trait=trait, group_by=group_by,
                  group_a="all", n_a=total_n, test="kruskal_wallis",
                  notes=f"skipped: {len(data)} usable group(s);{notes}")
        return result
    try:
        h_stat, p_value = stats.kruskal(*data)
    except ValueError as exc:                       # all values identical
        table.add(rq=rq, analysis=analysis, trait=trait, group_by=group_by,
                  group_a="all", n_a=total_n, test="kruskal_wallis",
                  notes=f"skipped: {exc};{notes}")
        return result
    df = len(data) - 1
    epsilon_sq = (h_stat - df) / (total_n - df) if total_n > df else math.nan
    table.add(rq=rq, analysis=analysis, trait=trait, group_by=group_by,
              group_a="all", n_a=total_n, test="kruskal_wallis",
              statistic=h_stat, df=df, p_value=p_value, effect=epsilon_sq,
              notes=f"k={len(labels)};epsilon_squared;{notes}")
    result.update(H=h_stat, p=p_value, df=df, epsilon_sq=epsilon_sq)

    pairs: list[tuple[str, str, float, float, float]] = []
    for i, a in enumerate(labels):
        for b in labels[i + 1:]:
            try:
                u_stat, p_pair = stats.mannwhitneyu(groups[a], groups[b],
                                                   alternative="two-sided")
            except ValueError:
                continue
            delta = 2.0 * u_stat / (len(groups[a]) * len(groups[b])) - 1.0
            pairs.append((a, b, float(u_stat), float(p_pair), float(delta)))
    for (a, b, u_stat, p_pair, delta), p_adj in zip(
        pairs, bh_adjust([p for *_, p, _d in pairs])
    ):
        table.add(rq=rq, analysis=analysis, trait=trait, group_by=group_by,
                  group_a=a, group_b=b, n_a=len(groups[a]),
                  n_b=len(groups[b]),
                  mean_a=describe(groups[a])["mean"],
                  mean_b=describe(groups[b])["mean"],
                  median_a=describe(groups[a])["median"],
                  median_b=describe(groups[b])["median"],
                  test="mann_whitney_u", statistic=u_stat, p_value=p_pair,
                  p_adj_bh=p_adj, significant_bh="yes" if p_adj < 0.05 else "no",
                  effect=delta, notes="cliffs_delta;two_sided;" + notes)
    return result


def contingency(
    table: StatTable,
    *,
    rq: str,
    analysis: str,
    trait: str,
    group_by: str,
    counts: dict[str, dict[str, int]],
    labels: tuple[str, ...],
    order: tuple[str, ...] | None = None,
    notes: str = "",
    min_expected: float = 5.0,
) -> dict[str, object]:
    """Chi-square on a group x label table, plus Fisher for 2x2 and per-row rates.

    ``counts[group][label]`` holds absolute counts; ``labels[0]`` is the "event"
    (e.g. ``Complete`` or ``Length shift``).  Per-group event rates with Wilson
    95 % confidence intervals are written as ``descriptive`` rows so the
    direction of any effect stays readable next to the p-value.
    """
    groups = [g for g in (order or tuple(counts)) if counts.get(g)]
    matrix = np.array([[counts[g].get(lab, 0) for lab in labels] for g in groups],
                      dtype=int)
    result: dict[str, object] = {"labels": tuple(groups), "p": math.nan}
    if matrix.size == 0 or matrix.sum() == 0:
        table.add(rq=rq, analysis=analysis, trait=trait, group_by=group_by,
                  group_a="all", test="chi_square", notes=f"skipped: empty;{notes}")
        return result

    for group, row in zip(groups, matrix):
        k, n = int(row[0]), int(row.sum())
        lo, hi = wilson_ci(k, n)
        rate = 100.0 * k / n if n else math.nan
        table.add(rq=rq, analysis=analysis, trait=trait, group_by=group_by,
                  group_a=group, n_a=n, mean_a=(k / n if n else math.nan),
                  test="descriptive",
                  notes=f"{labels[0]}={k}/{n};rate={_fmt(rate, 3)}%;"
                        f"wilson95={_fmt(100 * lo, 3)}-{_fmt(100 * hi, 3)}%;"
                        + notes)
    if len(groups) < 2:
        return result

    try:
        chi2, p_value, dof, expected = stats.chi2_contingency(matrix)
    except ValueError as exc:
        table.add(rq=rq, analysis=analysis, trait=trait, group_by=group_by,
                  group_a="all", test="chi_square",
                  notes=f"skipped: {exc};{notes}")
        return result
    cramers_v = math.sqrt(chi2 / (matrix.sum() * (min(matrix.shape) - 1)))
    low = int((expected < min_expected).sum())
    table.add(rq=rq, analysis=analysis, trait=trait, group_by=group_by,
              group_a="all", n_a=int(matrix.sum()), test="chi_square",
              statistic=chi2, df=dof, p_value=p_value, effect=cramers_v,
              notes=f"cramers_v;cells_expected_lt{min_expected:g}={low};" + notes)
    result.update(chi2=chi2, p=p_value, dof=dof, cramers_v=cramers_v,
                  low_expected=low)

    if matrix.shape == (2, 2):
        odds_ratio, p_fisher = stats.fisher_exact(matrix)
        table.add(rq=rq, analysis=analysis, trait=trait, group_by=group_by,
                  group_a=groups[0], group_b=groups[1],
                  n_a=int(matrix[0].sum()), n_b=int(matrix[1].sum()),
                  test="fisher_exact", p_value=p_fisher,
                  effect=odds_ratio, notes="two_sided_odds_ratio;" + notes)
        result["fisher_p"] = p_fisher
    return result


# --------------------------------------------------------------------------- #
# Derived quantities (all reuse Stage 3 columns verbatim)
# --------------------------------------------------------------------------- #
def array_key(row: dict[str, str]) -> tuple[str, str, str, str]:
    """``(tag, contig, strand, array_id)`` -- the join key between units and arrays.

    ``array_id`` is numbered per contig *and strand* (reverse-strand arrays restart
    at ``0``), so ``strand`` must be part of the key: three contigs in the cohort
    carry both a ``+`` and a ``-`` array with ``array_id == "0"``.
    """
    return row["tag"], row["contig"], row["strand"], row["array_id"]


def diploid_totals(haplotype_rows: list[dict[str, str]],
                   require_two_haploids: bool = True) -> list[dict[str, object]]:
    """Rebuild per-individual (diploid) CNV by summing the two haplotype rows.

    Stage 3 writes ``scope == "diploid"`` rows per haplotype task, so a sample's
    diploid copy number is the sum of its ``hap1`` + ``hap2`` ``haplotype``
    rows; this function performs exactly that aggregation.
    """
    per_sample: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in haplotype_rows:
        per_sample[row["sample_id"]].append(row)

    out: list[dict[str, object]] = []
    for sample, rows in sorted(per_sample.items()):
        haps = sorted({row["hap"] for row in rows})
        if require_two_haploids and len(haps) != 2:
            continue
        first = rows[0]
        out.append({
            "sample_id": sample,
            "superpopulation": first.get("superpopulation", ""),
            "population_abbreviation": first.get("population_abbreviation", ""),
            "phasing": first.get("phasing", ""),
            "assembly_method": first.get("assembly_method", ""),
            "n_haplotypes": len(haps),
            "n_units": sum(int(row["n_units"]) for row in rows),
            "n_units_complete": sum(int(row["n_units_complete"]) for row in rows),
            "n_arrays": sum(int(row["n_arrays"]) for row in rows),
            "n_arrays_complete": sum(int(row["n_arrays_complete"]) for row in rows),
        })
    return out


def units_with_context(units: list[dict[str, str]],
                       arrays: list[dict[str, str]]) -> list[dict[str, str]]:
    """Copy each unit and attach its array's ``chr``/``status``/``n_units``."""
    index = {array_key(row): row for row in arrays}
    out: list[dict[str, str]] = []
    for unit in units:
        array = index.get(array_key(unit))
        enriched = dict(unit)
        enriched["chr"] = array["chr"] if array else ""
        enriched["status"] = array["status"] if array else ""
        enriched["array_n_units"] = array["n_units"] if array else "0"
        out.append(enriched)
    return out


def is_reliable(unit: dict[str, str]) -> bool:
    """``len_reliable == True`` (11 edge units in the cohort are marked False)."""
    return unit.get("len_reliable") == "True"


def is_shifted(unit: dict[str, str]) -> bool:
    """Stage 3's ``length_shifted`` flag, restricted to reliable lengths."""
    return is_reliable(unit) and unit.get("length_shifted") == "True"


def unit_class(unit: dict[str, str]) -> str:
    """Coarse class used by the figures: Canonical / Length shift / Inversion."""
    if unit.get("strand") == "-":
        return "Inversion"
    if not is_reliable(unit):
        return "Unreliable"
    return "Length shift" if is_shifted(unit) else "Canonical"


def complete_array_units(
    units: list[dict[str, str]], arrays: list[dict[str, str]]
) -> list[tuple[dict[str, str], list[dict[str, str]]]]:
    """``[(array_row, units sorted by unit_index)]`` for every ``Complete`` array."""
    by_array: dict[tuple[str, str, str, str], list[dict[str, str]]] = defaultdict(list)
    for unit in units:
        by_array[array_key(unit)].append(unit)
    out = []
    for array in arrays:
        if array["status"] != "Complete":
            continue
        members = sorted(by_array.get(array_key(array), []),
                         key=lambda u: int(u["unit_index"]))
        out.append((array, members))
    out.sort(key=lambda pair: (int(pair[0]["n_units"]), pair[0]["tag"],
                               pair[0]["contig"], pair[0]["strand"],
                               int(pair[0]["array_id"])))
    return out


# --------------------------------------------------------------------------- #
# RQ1 -- copy-number variation and assembly QC
# --------------------------------------------------------------------------- #
def _superpop_rows(rows: list[dict[str, object]]) -> list[dict[str, object]]:
    """Keep only rows whose ``superpopulation`` is one of the five HPRC groups."""
    return [row for row in rows if row.get("superpopulation") in SUPERPOPS]


def analyse_rq1(units: list[dict[str, str]], arrays: list[dict[str, str]],
                cnv: list[dict[str, str]], table: StatTable) -> dict[str, object]:
    """Copy-number totals, superpopulation/chromosome tests and QC rates (RQ1)."""
    del units  # RQ1 is entirely array/copy-number level
    result: dict[str, object] = {}
    haplo = [row for row in cnv if row["scope"] == "haplotype"]
    diplo = diploid_totals(haplo)
    complete = [row for row in arrays if row["status"] == "Complete"]
    result.update(n_haplotypes=len(haplo), n_individuals=len(diplo),
                  n_arrays=len(arrays), n_arrays_complete=len(complete))

    # ---- totals -----------------------------------------------------------
    hap_vals = [int(row["n_units"]) for row in haplo]
    hap_complete = [int(row["n_units_complete"]) for row in haplo]
    dip_vals = [int(row["n_units"]) for row in diplo]
    dip_complete = [int(row["n_units_complete"]) for row in diplo]
    result["haploid"] = table.describe(
        rq="RQ1", analysis="cnv_totals", trait="haploid_total_cnv",
        group_by="scope=haplotype", label="all_haplotypes", values=hap_vals,
        notes=f"source=cnv_summary;scope=haplotype;unit=haplotype;"
              f"units_sum={sum(hap_vals)}")
    result["diploid"] = table.describe(
        rq="RQ1", analysis="cnv_totals", trait="diploid_total_cnv",
        group_by="scope=diploid(derived)", label="all_individuals",
        values=dip_vals,
        notes=f"derived_from=haplotype;sum_of_2_haplotypes;unit=individual;"
              f"units_sum={sum(dip_vals)}")
    result["haploid_complete"] = table.describe(
        rq="RQ1", analysis="cnv_totals", trait="haploid_complete_cnv",
        group_by="scope=haplotype", label="all_haplotypes", values=hap_complete,
        notes="n_units_complete;Complete arrays only")
    result["diploid_complete"] = table.describe(
        rq="RQ1", analysis="cnv_totals", trait="diploid_complete_cnv",
        group_by="scope=diploid(derived)", label="all_individuals",
        values=dip_complete,
        notes="n_units_complete;derived_from=haplotype")

    # ---- per-chromosome descriptives (array_qc verbatim) -------------------
    chr_order = ACRO + (ACRO_LABEL,)
    per_chr: dict[str, dict[str, int]] = {}
    for chrom in chr_order:
        rows = [row for row in arrays if row["chr"] == chrom]
        comp = [row for row in rows if row["status"] == "Complete"]
        per_chr[chrom] = {
            "n_arrays": len(rows),
            "n_complete": len(comp),
            "n_truncated": len(rows) - len(comp),
            "units": sum(int(row["n_units"]) for row in rows),
            "units_complete": sum(int(row["n_units"]) for row in comp),
        }
        table.describe(rq="RQ1", analysis="cnv_per_chromosome",
                       trait="array_cnv_all", group_by="chr", label=chrom,
                       values=[int(row["n_units"]) for row in rows],
                       notes="source=array_qc;all_status;unit=array")
        table.describe(rq="RQ1", analysis="cnv_per_chromosome",
                       trait="complete_array_cnv", group_by="chr", label=chrom,
                       values=[int(row["n_units"]) for row in comp],
                       notes="source=array_qc;status=Complete;unit=array")
    result["per_chr"] = per_chr

    # ---- superpopulation summary table -------------------------------------
    superpop_stats = []
    for pop in SUPERPOPS:
        haps = [row for row in haplo if row["superpopulation"] == pop]
        indivs = [row for row in diplo if row["superpopulation"] == pop]
        superpop_stats.append({
            "superpopulation": pop,
            "n_haplotypes": len(haps),
            "n_individuals": len(indivs),
            "median_haploid": describe([int(r["n_units"]) for r in haps])["median"],
            "median_diploid": describe([int(r["n_units"]) for r in indivs])["median"],
            "median_complete": describe([int(r["n_units_complete"])
                                         for r in haps])["median"],
        })
    result["superpop_stats"] = superpop_stats

    # ---- Kruskal-Wallis: superpopulations ---------------------------------
    result["kw_haploid_superpop"] = kruskal_pairwise(
        table, rq="RQ1", analysis="cnv_superpopulation",
        trait="haploid_total_cnv", group_by="superpopulation",
        groups=groups_by(_superpop_rows(haplo), "superpopulation", "n_units"),
        order=SUPERPOPS, notes="unit=haplotype;unassigned_excluded")
    result["kw_diploid_superpop"] = kruskal_pairwise(
        table, rq="RQ1", analysis="cnv_superpopulation",
        trait="diploid_total_cnv", group_by="superpopulation",
        groups=groups_by(_superpop_rows(diplo), "superpopulation", "n_units"),
        order=SUPERPOPS, notes="unit=individual;derived_from=haplotype")
    result["kw_haploid_complete_superpop"] = kruskal_pairwise(
        table, rq="RQ1", analysis="cnv_superpopulation_complete_only",
        trait="haploid_complete_cnv", group_by="superpopulation",
        groups=groups_by(_superpop_rows(haplo), "superpopulation",
                         "n_units_complete"),
        order=SUPERPOPS, notes="Complete arrays only;unassigned_excluded")

    # ---- Kruskal-Wallis: acrocentric chromosomes (Complete only) ----------
    result["kw_complete_chr"] = kruskal_pairwise(
        table, rq="RQ1", analysis="cnv_chromosome_complete_only",
        trait="complete_array_cnv", group_by="chr",
        groups=groups_by([row for row in complete if row["chr"] in ACRO],
                         "chr", "n_units"),
        order=ACRO, notes="status=Complete;unit=array;unassigned_excluded")
    result["kw_haplotype_chr_complete"] = kruskal_pairwise(
        table, rq="RQ1", analysis="cnv_chromosome_complete_only",
        trait="haplotype_chr_complete_cnv", group_by="chr",
        groups=groups_by([row for row in cnv if row["scope"] == "haplotype_chr"
                          and row["chr"] in ACRO], "chr", "n_units_complete"),
        order=ACRO, notes="scope=haplotype_chr;n_units_complete;"
                          "unit=haplotype-chromosome;zeros_included")
    # Same comparison restricted to haplotype-chromosomes that actually carry a
    # Complete array, i.e. copy number *given* that the array passed flank QC.
    result["kw_haplotype_chr_complete_positive"] = kruskal_pairwise(
        table, rq="RQ1", analysis="cnv_chromosome_complete_only",
        trait="haplotype_chr_complete_cnv_positive", group_by="chr",
        groups=groups_by([row for row in cnv if row["scope"] == "haplotype_chr"
                          and row["chr"] in ACRO
                          and int(row["n_arrays_complete"]) > 0],
                         "chr", "n_units_complete"),
        order=ACRO, notes="scope=haplotype_chr;n_arrays_complete>0;"
                          "unit=haplotype-chromosome")
    return result


def analyse_qc_rates(arrays: list[dict[str, str]],
                     table: StatTable) -> dict[str, object]:
    """``Complete`` vs ``Truncated`` rates by chromosome, method and phasing (RQ1).

    Every test is at the **array** level; arrays inside one haplotype are not
    independent observations, so p-values are descriptive of assembly structure
    rather than population-level inference (recorded in ``notes``).
    """
    result: dict[str, object] = {}
    chr_order = ACRO + (ACRO_LABEL,)
    note = "unit=array;arrays_within_a_haplotype_are_not_independent"

    def counts_by(key: str, order: tuple[str, ...] | None = None
                  ) -> dict[str, dict[str, int]]:
        counts: dict[str, dict[str, int]] = {}
        for label in (order or ()):
            counts[label] = {"Complete": 0, "Truncated": 0}
        for row in arrays:
            bucket = counts.setdefault(row[key], {"Complete": 0, "Truncated": 0})
            bucket[row["status"]] = bucket.get(row["status"], 0) + 1
        if order:
            return {label: counts[label] for label in order}
        return dict(sorted(counts.items()))

    chr_all = counts_by("chr", chr_order)
    chr_acro = {chrom: chr_all[chrom] for chrom in ACRO}
    by_method = counts_by("assembly_method")
    by_phasing = counts_by("phasing")
    by_superpop = counts_by("superpopulation")
    result.update(chr_all=chr_all, chr_acro=chr_acro, by_method=by_method,
                  by_phasing=by_phasing, by_superpop=by_superpop)

    contingency(table, rq="RQ1", analysis="qc_status_by_chromosome",
                trait="array_status", group_by="chr", counts=chr_all,
                labels=("Complete", "Truncated"), order=chr_order, notes=note)
    contingency(table, rq="RQ1", analysis="qc_status_by_chromosome_assigned",
                trait="array_status", group_by="chr", counts=chr_acro,
                labels=("Complete", "Truncated"), order=ACRO,
                notes=note + ";acrocentric_unassigned_excluded")
    contingency(table, rq="RQ1", analysis="qc_status_by_assembly_method",
                trait="array_status", group_by="assembly_method",
                counts=by_method, labels=("Complete", "Truncated"),
                notes=note)
    contingency(table, rq="RQ1", analysis="qc_status_by_phasing",
                trait="array_status", group_by="phasing", counts=by_phasing,
                labels=("Complete", "Truncated"), notes=note)
    contingency(table, rq="RQ1", analysis="qc_status_by_superpopulation",
                trait="array_status", group_by="superpopulation",
                counts=by_superpop, labels=("Complete", "Truncated"),
                notes=note)
    return result


# --------------------------------------------------------------------------- #
# RQ2 -- intra-array structural heterogeneity
# --------------------------------------------------------------------------- #
def analyse_rq2(units: list[dict[str, str]], arrays: list[dict[str, str]],
                table: StatTable) -> dict[str, object]:
    """Length-shift and inversion frequency, and their distribution (RQ2)."""
    result: dict[str, object] = {}
    ctx = units_with_context(units, arrays)
    reliable = [unit for unit in ctx if is_reliable(unit)]
    shifted = [unit for unit in reliable if is_shifted(unit)]
    canonical = [unit for unit in reliable if not is_shifted(unit)]
    contractions = [unit for unit in shifted if int(unit["unit_len"]) < SHIFT_MIN]
    expansions = [unit for unit in shifted if int(unit["unit_len"]) > SHIFT_MAX]
    inverted = [unit for unit in ctx if unit["strand"] == "-"]

    by_key: dict[tuple[str, str, str, str], list[dict[str, str]]] = defaultdict(list)
    for unit in ctx:
        by_key[array_key(unit)].append(unit)
    inverted_arrays = {key for key, members in by_key.items()
                       if any(unit["strand"] == "-" for unit in members)}
    mixed_arrays = {key for key, members in by_key.items()
                    if len({unit["strand"] for unit in members}) > 1}
    fully_inverted = {key for key, members in by_key.items()
                      if members and all(u["strand"] == "-" for u in members)}

    result.update(
        n_units=len(ctx), n_reliable=len(reliable),
        n_unreliable=len(ctx) - len(reliable),
        n_shifted=len(shifted), n_canonical=len(canonical),
        n_contractions=len(contractions), n_expansions=len(expansions),
        n_shifted_flagged=sum(1 for unit in ctx
                              if unit["length_shifted"] == "True"),
        n_inverted_units=len(inverted), n_inverted_arrays=len(inverted_arrays),
        n_mixed_arrays=len(mixed_arrays), n_fully_inverted=len(fully_inverted),
    )

    # ---- descriptives -----------------------------------------------------
    table.describe(rq="RQ2", analysis="unit_length_shift", trait="unit_len",
                   group_by="length_shifted", label="length_shifted",
                   values=[int(unit["unit_len"]) for unit in shifted],
                   notes="len_reliable=True;length_shifted=True;unit=unit")
    table.describe(rq="RQ2", analysis="unit_length_shift", trait="unit_len",
                   group_by="length_shifted", label="canonical",
                   values=[int(unit["unit_len"]) for unit in canonical],
                   notes="len_reliable=True;length_shifted=False;unit=unit")
    table.describe(rq="RQ2", analysis="unit_length_shift", trait="unit_len",
                   group_by="shift_direction", label="contraction",
                   values=[int(unit["unit_len"]) for unit in contractions],
                   notes=f"unit_len<{SHIFT_MIN}")
    table.describe(rq="RQ2", analysis="unit_length_shift", trait="unit_len",
                   group_by="shift_direction", label="expansion",
                   values=[int(unit["unit_len"]) for unit in expansions],
                   notes=f"unit_len>{SHIFT_MAX}")
    table.describe(rq="RQ2", analysis="unit_length_shift",
                   trait="abs_dev_from_canonical", group_by="length_shifted",
                   label="length_shifted",
                   values=[abs(int(u["dev_from_canonical"])) for u in shifted],
                   notes=f"reference={CANON}bp;unit=unit")
    table.describe(rq="RQ2", analysis="strand_inversion", trait="unit_len",
                   group_by="strand", label="reverse_minus",
                   values=[int(unit["unit_len"]) for unit in inverted],
                   notes="strand='-';unit=unit")
    table.add(rq="RQ2", analysis="unit_length_shift", trait="shift_fraction",
              group_by="all", group_a="all_units", n_a=len(reliable),
              mean_a=(len(shifted) / len(reliable) if reliable else math.nan),
              test="descriptive",
              notes=f"shifted={len(shifted)}/{len(reliable)};"
                    f"contractions={len(contractions)};"
                    f"expansions={len(expansions)};"
                    f"unreliable_excluded={len(ctx) - len(reliable)}")
    table.add(rq="RQ2", analysis="strand_inversion", trait="inversion_fraction",
              group_by="all", group_a="all_units", n_a=len(ctx),
              mean_a=(len(inverted) / len(ctx) if ctx else math.nan),
              test="descriptive",
              notes=f"inverted={len(inverted)}/{len(ctx)};"
                    f"arrays_with_inversion={len(inverted_arrays)};"
                    f"fully_inverted_arrays={len(fully_inverted)};"
                    f"mixed_strand_arrays={len(mixed_arrays)}")
    # ---- per-chromosome / per-superpopulation shift rates ------------------
    chr_order = ACRO + (ACRO_LABEL,)
    by_chr = {chrom: {"Length shift": 0, "Canonical": 0} for chrom in chr_order}
    by_superpop = {pop: {"Length shift": 0, "Canonical": 0} for pop in SUPERPOPS}
    by_method: dict[str, dict[str, int]] = {}
    by_phasing: dict[str, dict[str, int]] = {}
    for unit in reliable:
        moved = "Length shift" if is_shifted(unit) else "Canonical"
        if unit["chr"] in by_chr:
            by_chr[unit["chr"]][moved] += 1
        if unit["superpopulation"] in by_superpop:
            by_superpop[unit["superpopulation"]][moved] += 1
        by_method.setdefault(unit["assembly_method"],
                             {"Length shift": 0, "Canonical": 0})[moved] += 1
        by_phasing.setdefault(unit["phasing"],
                              {"Length shift": 0, "Canonical": 0})[moved] += 1
    result.update(by_chr=by_chr, by_superpop=by_superpop, by_method=by_method,
                  by_phasing=by_phasing)
    note = "unit=unit;len_reliable_only"
    contingency(table, rq="RQ2", analysis="shift_by_chromosome",
                trait="length_shifted", group_by="chr", counts=by_chr,
                labels=("Length shift", "Canonical"), order=chr_order,
                notes=note)
    contingency(table, rq="RQ2", analysis="shift_by_chromosome_assigned",
                trait="length_shifted", group_by="chr",
                counts={chrom: by_chr[chrom] for chrom in ACRO},
                labels=("Length shift", "Canonical"), order=ACRO,
                notes=note + ";acrocentric_unassigned_excluded")
    contingency(table, rq="RQ2", analysis="shift_by_superpopulation",
                trait="length_shifted", group_by="superpopulation",
                counts=by_superpop, labels=("Length shift", "Canonical"),
                order=SUPERPOPS, notes=note)
    contingency(table, rq="RQ2", analysis="shift_by_assembly_method",
                trait="length_shifted", group_by="assembly_method",
                counts=by_method, labels=("Length shift", "Canonical"),
                notes=note)
    contingency(table, rq="RQ2", analysis="shift_by_phasing",
                trait="length_shifted", group_by="phasing",
                counts=by_phasing, labels=("Length shift", "Canonical"),
                notes=note)

    # ---- inversions: array-level presence ---------------------------------
    status_counts: dict[str, dict[str, int]] = {"Complete": {}, "Truncated": {}}
    chr_counts = {chrom: {"Inversion": 0, "Forward only": 0}
                  for chrom in chr_order}
    for array in arrays:
        key = array_key(array)
        has_inv = key in inverted_arrays
        bucket = status_counts.setdefault(array["status"], {})
        bucket["Inversion"] = bucket.get("Inversion", 0) + int(has_inv)
        bucket["Forward only"] = bucket.get("Forward only", 0) + int(not has_inv)
        if array["chr"] in chr_counts:
            chr_counts[array["chr"]]["Inversion"] += int(has_inv)
            chr_counts[array["chr"]]["Forward only"] += int(not has_inv)
    result["inversion_status"] = status_counts
    contingency(table, rq="RQ2", analysis="inversion_by_status",
                trait="array_has_inversion", group_by="status",
                counts=status_counts, labels=("Inversion", "Forward only"),
                order=("Complete", "Truncated"),
                notes="unit=array;unit_has_strand_minus;expect_small_cells")
    contingency(table, rq="RQ2", analysis="inversion_by_chromosome",
                trait="array_has_inversion", group_by="chr",
                counts=chr_counts, labels=("Inversion", "Forward only"),
                order=chr_order,
                notes="unit=array;only_11_arrays_cohort_wide;expect_small_cells")
    return result


def analyse_boundaries(units: list[dict[str, str]], arrays: list[dict[str, str]],
                       table: StatTable) -> dict[str, object]:
    """Test whether length shifts enrich at array edges (``unit_index`` 0 / last).

    Only arrays with >= 2 units are used, so "first/last" is meaningful, and only
    reliable unit lengths.  Note that edge units are measured with different
    methods (``next_start`` for the first unit, ``end-start`` for the last), so
    the result is reported with that caveat.
    """
    ctx = units_with_context(units, arrays)
    usable = [unit for unit in ctx
              if is_reliable(unit) and int(unit["array_n_units"]) >= 2]
    boundary: list[dict[str, str]] = []
    interior: list[dict[str, str]] = []
    for unit in usable:
        index = int(unit["unit_index"])
        last = int(unit["array_n_units"]) - 1
        (boundary if index == 0 or index == last else interior).append(unit)

    counts = {
        "boundary": {"Length shift": sum(1 for u in boundary if is_shifted(u)),
                     "Canonical": sum(1 for u in boundary if not is_shifted(u))},
        "interior": {"Length shift": sum(1 for u in interior if is_shifted(u)),
                     "Canonical": sum(1 for u in interior if not is_shifted(u))},
    }
    contingency(table, rq="RQ2", analysis="shift_at_array_boundary",
                trait="length_shifted", group_by="unit_position",
                counts=counts, labels=("Length shift", "Canonical"),
                order=("boundary", "interior"),
                notes="boundary=unit_index_0_or_last;arrays_with_ge2_units;"
                      "len_reliable_only")
    kruskal_pairwise(
        table, rq="RQ2", analysis="deviation_at_array_boundary",
        trait="abs_dev_from_canonical", group_by="unit_position",
        groups={"boundary": [abs(int(u["dev_from_canonical"])) for u in boundary],
                "interior": [abs(int(u["dev_from_canonical"])) for u in interior]},
        order=("boundary", "interior"),
        notes="arrays_with_ge2_units;len_reliable_only;"
              "edge_length_methods_differ")
    for label, members in (("boundary", boundary), ("interior", interior)):
        table.describe(rq="RQ2", analysis="deviation_at_array_boundary",
                       trait="unit_len", group_by="unit_position", label=label,
                       values=[int(u["unit_len"]) for u in members],
                       notes="arrays_with_ge2_units;len_reliable_only")
    table.add(rq="RQ2", analysis="shift_at_array_boundary",
              trait="boundary_share_of_shifted", group_by="unit_position",
              group_a="all_units", n_a=len(boundary) + len(interior),
              mean_a=(len(boundary) / (len(boundary) + len(interior))
                      if (boundary or interior) else math.nan),
              test="descriptive",
              notes=f"boundary_units={len(boundary)};"
                    f"interior_units={len(interior)};"
                    f"boundary_shifted={counts['boundary']['Length shift']};"
                    f"interior_shifted={counts['interior']['Length shift']}")
    return {"counts": counts, "n_boundary": len(boundary),
            "n_interior": len(interior)}


# --------------------------------------------------------------------------- #
# Readable report
# --------------------------------------------------------------------------- #
def _p(value: object) -> str:
    """Format a p-value compactly."""
    try:
        p = float(value)
    except (TypeError, ValueError):
        return "n/a"
    if not math.isfinite(p):
        return "n/a"
    if p <= 0.0:
        return "< 1e-300"
    return f"{p:.2e}" if p < 1e-3 else f"{p:.4f}"


def _row_for(rows: list[dict[str, object]], analysis: str,
             test: str) -> dict[str, object]:
    """First row matching ``analysis``/``test`` (the omnibus row)."""
    for row in rows:
        if row["analysis"] == analysis and row["test"] == test:
            return row
    return {}


def _int(value: object) -> str:
    """Thousands-separated integer."""
    try:
        return f"{int(float(value)):,}"
    except (TypeError, ValueError):
        return "n/a"


def _num(value: object, digits: int = 1) -> str:
    """Fixed-width decimal, ``n/a`` when missing."""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return "n/a"
    if not math.isfinite(number):
        return "n/a"
    return f"{number:.{digits}f}"


def _kw_analysis(key: str) -> str:
    """Map an RQ1 result key to the ``analysis`` id used in ``stats_cnv.tsv``."""
    return {
        "kw_haploid_superpop": "cnv_superpopulation",
        "kw_diploid_superpop": "cnv_superpopulation",
        "kw_haploid_complete_superpop": "cnv_superpopulation_complete_only",
        "kw_complete_chr": "cnv_chromosome_complete_only",
        "kw_haplotype_chr_complete": "cnv_chromosome_complete_only",
        "kw_haplotype_chr_complete_positive": "cnv_chromosome_complete_only",
    }[key]


def build_summary(rq1: dict[str, object], qc: dict[str, object],
                  rows_cnv: list[dict[str, object]], run_ids: str = "") -> str:
    """Render the RQ1 half of ``stage4_summary.txt`` (arrays/QC/CNV)."""
    hap, dip = rq1["haploid"], rq1["diploid"]
    hap_c, dip_c = rq1["haploid_complete"], rq1["diploid_complete"]
    out: list[str] = []
    add = out.append

    add("=" * 78)
    add("Stage 4 -- Downstream statistical profiling of human 45S rDNA arrays")
    add("=" * 78)
    add(f"stage3 run_id        : {run_ids or 'n/a'}")
    add("inputs               : results/tables/{units_master,array_qc,cnv_summary}.tsv")
    add("outputs              : results/tables/{stats_cnv,stats_sv}.tsv")
    add("                       results/figures/{figA,figB,figC}_*.{png,pdf}")
    add("")
    add(f"haplotypes           : {_int(rq1['n_haplotypes'])}")
    add(f"diploid individuals  : {_int(rq1['n_individuals'])}")
    add(f"tandem arrays        : {_int(rq1['n_arrays'])} "
        f"({_int(rq1['n_arrays_complete'])} Complete, "
        f"{100 * rq1['n_arrays_complete'] / rq1['n_arrays']:.1f} %)")
    add("")
    add("-" * 78)
    add("RQ1  COPY-NUMBER VARIATION & ASSEMBLY QC")
    add("-" * 78)
    add("rDNA copy number per haplotype (all arrays, all chromosomes)")
    add(f"  n = {_int(hap['n'])}  mean = {_num(hap['mean'])}  median = "
        f"{_num(hap['median'])}  q1-q3 = {_num(hap['q1'])}-{_num(hap['q3'])}  "
        f"range = {_int(hap['min'])}-{_int(hap['max'])}")
    add("rDNA copy number per diploid individual (sum of both haplotypes)")
    add(f"  n = {_int(dip['n'])}  mean = {_num(dip['mean'])}  median = "
        f"{_num(dip['median'])}  q1-q3 = {_num(dip['q1'])}-{_num(dip['q3'])}  "
        f"range = {_int(dip['min'])}-{_int(dip['max'])}")
    add("Complete-array-only copy number (lower bound: 568 arrays pass flank QC)")
    add(f"  haploid  n = {_int(hap_c['n'])}  mean = {_num(hap_c['mean'])}  "
        f"median = {_num(hap_c['median'])}  range = {_int(hap_c['min'])}-"
        f"{_int(hap_c['max'])}")
    add(f"  diploid  n = {_int(dip_c['n'])}  mean = {_num(dip_c['mean'])}  "
        f"median = {_num(dip_c['median'])}  range = {_int(dip_c['min'])}-"
        f"{_int(dip_c['max'])}")
    add("")
    add("Per acrocentric chromosome (array_qc.tsv verbatim)")
    add("  chromosome                arrays  Complete  rate%    units  "
        "units_Complete  med CNV (Complete)")
    for chrom, stats in rq1["per_chr"].items():
        rate = (100 * stats["n_complete"] / stats["n_arrays"]
                if stats["n_arrays"] else 0.0)
        med = ""
        for row in rows_cnv:
            if (row["analysis"] == "cnv_per_chromosome"
                    and row["trait"] == "complete_array_cnv"
                    and row["group_a"] == chrom):
                med = row["median_a"]
                break
        add(f"  {chrom:<24s}{stats['n_arrays']:>8,}{stats['n_complete']:>10,}"
            f"{rate:>8.1f}{stats['units']:>9,}{stats['units_complete']:>16,}"
            f"{_num(med):>21}")
    add("")
    add("Per superpopulation (unassigned excluded from the tests)")
    add("  superpop  haplotypes  individuals  med haploid  med diploid  "
        "med Complete")
    for stats in rq1["superpop_stats"]:
        add(f"  {stats['superpopulation']:<9s}{stats['n_haplotypes']:>12,}"
            f"{stats['n_individuals']:>13,}{_num(stats['median_haploid']):>13}"
            f"{_num(stats['median_diploid']):>13}"
            f"{_num(stats['median_complete']):>15}")
    add("")
    add("Kruskal-Wallis + pairwise Mann-Whitney U (Benjamini-Hochberg FDR)")
    for label, key, trait in (
        ("haploid total CNV by superpopulation", "kw_haploid_superpop",
         "haploid_total_cnv"),
        ("diploid total CNV by superpopulation", "kw_diploid_superpop",
         "diploid_total_cnv"),
        ("haploid Complete-only CNV by superpopulation",
         "kw_haploid_complete_superpop", "haploid_complete_cnv"),
        ("Complete-array CNV by chromosome", "kw_complete_chr",
         "complete_array_cnv"),
        ("Complete CNV per haplotype-chromosome (zeros included)",
         "kw_haplotype_chr_complete", "haplotype_chr_complete_cnv"),
        ("Complete CNV per haplotype-chromosome (>=1 Complete array)",
         "kw_haplotype_chr_complete_positive",
         "haplotype_chr_complete_cnv_positive"),
    ):
        kw = rq1[key]
        pairs = [row for row in rows_cnv
                 if row["analysis"] == _kw_analysis(key)
                 and row["trait"] == trait
                 and row["test"] == "mann_whitney_u"]
        sig = [row for row in pairs if row["significant_bh"] == "yes"]
        add(f"  {label}")
        add(f"    H = {_num(kw.get('H'), 2)}  df = {kw.get('df', 'n/a')}  "
            f"p = {_p(kw.get('p'))}  epsilon^2 = {_num(kw.get('epsilon_sq'), 3)}"
            f"  BH-significant pairs = {len(sig)}/{len(pairs)}")
        for row in sig:
            add(f"      {row['group_a']} vs {row['group_b']}: p = "
                f"{_p(row['p_value'])}, q = {_p(row['p_adj_bh'])}, "
                f"mean {_num(row['mean_a'])} vs {_num(row['mean_b'])}, "
                f"median {_num(row['median_a'])} vs {_num(row['median_b'])}, "
                f"Cliff d = {_num(row['effect'], 2)}")
    add("")
    add("Complete vs Truncated arrays (chi-square; Fisher exact where 2x2)")
    for label, analysis in (
        ("by chromosome (incl. unassigned)", "qc_status_by_chromosome"),
        ("by chromosome (assigned only)", "qc_status_by_chromosome_assigned"),
        ("by assembly_method", "qc_status_by_assembly_method"),
        ("by phasing", "qc_status_by_phasing"),
        ("by superpopulation", "qc_status_by_superpopulation"),
    ):
        row = _row_for(rows_cnv, analysis, "chi_square")
        fisher = _row_for(rows_cnv, analysis, "fisher_exact")
        extra = (f"  Fisher p = {_p(fisher['p_value'])} "
                 f"(OR = {_num(fisher['effect'], 3)})" if fisher else "")
        add(f"  {label:<34s} chi2 = {_num(row.get('statistic'), 1):>9}  df = "
            f"{str(row.get('df', 'n/a')):>2}  p = {_p(row.get('p_value'))}  "
            f"V = {_num(row.get('effect'), 3)}{extra}")
    add("  Complete-array recovery rates:")
    for label, key in (("chromosome", "chr_all"),
                       ("assembly_method", "by_method"),
                       ("phasing", "by_phasing")):
        parts = []
        for group, counts in qc[key].items():
            total = sum(counts.values())
            rate = 100 * counts.get("Complete", 0) / total if total else 0.0
            parts.append(f"{group} {counts.get('Complete', 0)}/{total} "
                         f"({rate:.1f}%)")
        add(f"    {label:<16s} " + "; ".join(parts))
    return "\n".join(out)


def _desc(rows: list[dict[str, object]], analysis: str, trait: str,
          label: str) -> dict[str, object]:
    """Descriptive row for ``(analysis, trait, label)`` (empty dict if absent)."""
    for row in rows:
        if (row["analysis"] == analysis and row["trait"] == trait
                and row["group_a"] == label and row["test"] == "descriptive"):
            return row
    return {}


def build_rq2_summary(rq2: dict[str, object], boundary: dict[str, object],
                      rows_sv: list[dict[str, object]]) -> str:
    """Render the RQ2 half of ``stage4_summary.txt`` (structural heterogeneity)."""
    out: list[str] = []
    add = out.append
    reliable = rq2["n_reliable"] or 1
    add("")
    add("-" * 78)
    add("RQ2  INTRA-ARRAY STRUCTURAL HETEROGENEITY")
    add("-" * 78)
    add(f"repeat units            : {_int(rq2['n_units'])} "
        f"(reliable length {_int(rq2['n_reliable'])}, "
        f"unreliable {_int(rq2['n_unreliable'])})")
    add(f"length-shifted units   : {_int(rq2['n_shifted'])}/"
        f"{_int(rq2['n_reliable'])} = "
        f"{100 * rq2['n_shifted'] / reliable:.1f} % of reliable units "
        f"({_int(rq2['n_shifted_flagged'])} carry the raw flag, i.e. "
        f"{_int(rq2['n_shifted_flagged'] - rq2['n_shifted'])} unreliable)")
    contraction = _desc(rows_sv, "unit_length_shift", "unit_len", "contraction")
    expansion = _desc(rows_sv, "unit_length_shift", "unit_len", "expansion")
    canonical = _desc(rows_sv, "unit_length_shift", "unit_len", "canonical")
    add(f"  contractions < {SHIFT_MIN:,} bp : {_int(rq2['n_contractions'])} "
        f"(median {_num(contraction.get('median_a'), 0)} bp)")
    add(f"  expansions   > {SHIFT_MAX:,} bp : {_int(rq2['n_expansions'])} "
        f"(median {_num(expansion.get('median_a'), 0)} bp)")
    add(f"  canonical units       : {_int(rq2['n_canonical'])} "
        f"(median {_num(canonical.get('median_a'), 0)} bp)")
    add(f"strand inversions       : {_int(rq2['n_inverted_units'])} units on the "
        f"'-' strand in {_int(rq2['n_inverted_arrays'])} arrays "
        f"({_int(rq2['n_fully_inverted'])} fully inverted, "
        f"{_int(rq2['n_mixed_arrays'])} arrays mix '+' and '-')")
    add("")
    add("Length-shift rate by chromosome (reliable units)")
    add("  chromosome                units  shifted  rate%")
    for chrom, counts in rq2["by_chr"].items():
        total = counts["Length shift"] + counts["Canonical"]
        rate = 100 * counts["Length shift"] / total if total else 0.0
        add(f"  {chrom:<24s}{total:>8,}{counts['Length shift']:>9,}{rate:>8.1f}")
    add("Length-shift rate by superpopulation (reliable units)")
    add("  superpop      units  shifted  rate%")
    for pop, counts in rq2["by_superpop"].items():
        total = counts["Length shift"] + counts["Canonical"]
        rate = 100 * counts["Length shift"] / total if total else 0.0
        add(f"  {pop:<10s}{total:>8,}{counts['Length shift']:>9,}{rate:>8.1f}")
    add("")
    add("Tests (chi-square unless stated; Fisher exact added for 2x2 tables)")
    for label, analysis, test in (
        ("shift rate by chromosome (incl. unassigned)", "shift_by_chromosome",
         "chi_square"),
        ("shift rate by chromosome (assigned only)",
         "shift_by_chromosome_assigned", "chi_square"),
        ("shift rate by superpopulation", "shift_by_superpopulation",
         "chi_square"),
        ("shift rate by assembly_method", "shift_by_assembly_method",
         "chi_square"),
        ("shift rate by phasing", "shift_by_phasing", "chi_square"),
        ("inverted arrays vs Complete/Truncated", "inversion_by_status",
         "fisher_exact"),
        ("inverted arrays by chromosome", "inversion_by_chromosome",
         "chi_square"),
        ("shift enrichment at array boundary", "shift_at_array_boundary",
         "fisher_exact"),
        ("|dev| boundary vs interior (Kruskal-Wallis)",
         "deviation_at_array_boundary", "kruskal_wallis"),
        ("|dev| boundary vs interior (Mann-Whitney U)",
         "deviation_at_array_boundary", "mann_whitney_u"),
    ):
        row = _row_for(rows_sv, analysis, test)
        if not row:
            add(f"  {label:<46s} n/a")
            continue
        if test == "fisher_exact":
            detail = f"OR = {_num(row.get('effect'), 3)}"
        else:
            detail = (f"stat = {_num(row.get('statistic'), 2)}, "
                      f"effect = {_num(row.get('effect'), 3)}")
        add(f"  {label:<46s} {detail:<40s} p = {_p(row.get('p_value'))}  "
            f"n = {_int(row.get('n_a'))}")
    add("")
    add("Array-boundary check (first/last unit vs interior, arrays with >= 2 units)")
    add(f"  boundary units = {_int(boundary['n_boundary'])} "
        f"({_int(boundary['counts']['boundary']['Length shift'])} shifted), "
        f"interior units = {_int(boundary['n_interior'])} "
        f"({_int(boundary['counts']['interior']['Length shift'])} shifted)")
    add("  caveat: edge lengths come from different estimators (next_start for the")
    add("  first unit, end-start for the final unit), so an edge effect can be")
    add("  partly methodological; the test is reported for completeness.")
    add("")
    add("Caveats")
    add("  * only 568/13,523 arrays (4.2 %) pass both flank checks, so Complete-only")
    add("    copy numbers are a lower bound rather than a cohort estimate;")
    add("  * 11,375 arrays cannot be named to a chromosome (shared p-arm/centromere)")
    add("    and are kept as acrocentric_unassigned in every total;")
    add("  * inversions (66 units in 11 arrays) are too sparse for per-chromosome")
    add("    inference - chi-square cells fall below 5 expected counts;")
    add("  * the length-shift rule is Stage 3's +/- 1 kb window around 44,838 bp.")
    return "\n".join(out)


def render_summary(rq1: dict[str, object], qc: dict[str, object],
                   rq2: dict[str, object], boundary: dict[str, object],
                   rows_cnv: list[dict[str, object]],
                   rows_sv: list[dict[str, object]],
                   run_ids: str = "") -> str:
    """Full ``stage4_summary.txt`` text (RQ1 report + RQ2 report)."""
    return "\n".join([
        build_summary(rq1, qc, rows_cnv, run_ids),
        build_rq2_summary(rq2, boundary, rows_sv),
        "",
    ])


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def _self_test() -> int:
    """Assert the statistical helpers on synthetic data (``--self-test``)."""
    checks: list[bool] = []

    def check(name: str, got: object, want: object) -> None:
        ok = got == want
        checks.append(ok)
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}"
              + ("" if ok else f"  (got {got!r}, want {want!r})"))

    check("BH adjustment flattens 0.01-0.04",
          [round(p, 4) for p in bh_adjust([0.01, 0.02, 0.03, 0.04])],
          [0.04, 0.04, 0.04, 0.04])
    check("BH passes NaN through", math.isnan(bh_adjust([math.nan])[0]), True)
    lo, hi = wilson_ci(50, 100)
    check("Wilson 50/100", (round(lo, 3), round(hi, 3)), (0.404, 0.596))
    check("Wilson empty", tuple(map(lambda v: math.isnan(v), wilson_ci(0, 0))),
          (True, True))
    check("describe median", describe([1, 2, 3, 4])["median"], 2.5)
    check("describe empty n", describe([])["n"], 0)

    base = {"sample_id": "S1", "superpopulation": "EUR",
            "population_abbreviation": "GBR", "phasing": "trio",
            "assembly_method": "hifiasm"}
    hap_rows = [
        {**base, "hap": "hap1", "n_units": "10", "n_units_complete": "4",
         "n_arrays": "3", "n_arrays_complete": "1"},
        {**base, "hap": "hap2", "n_units": "12", "n_units_complete": "4",
         "n_arrays": "4", "n_arrays_complete": "2"},
    ]
    diplo = diploid_totals(hap_rows)
    check("diploid sums both haplotypes",
          (len(diplo), diplo[0]["n_units"], diplo[0]["n_units_complete"],
           diplo[0]["n_arrays"]), (1, 22, 8, 7))
    check("diploid needs two haplotypes",
          len(diploid_totals(hap_rows[:1])), 0)

    table = StatTable()
    kruskal_pairwise(table, rq="RQ1", analysis="t", trait="x", group_by="g",
                     groups={"a": [1, 2, 3, 4, 5], "b": [10, 11, 12, 13, 14]})
    check("kruskal emits omnibus + one pair",
          [row["test"] for row in table.rows],
          ["kruskal_wallis", "mann_whitney_u"])
    check("kruskal omnibus p < 0.05", float(table.rows[0]["p_value"]) < 0.05, True)
    check("pair BH-significant", table.rows[1]["significant_bh"], "yes")
    check("Cliff's delta -1 (group A ranks lower)",
          float(table.rows[1]["effect"]), -1.0)

    table2 = StatTable()
    contingency(table2, rq="RQ1", analysis="c", trait="s", group_by="g",
                counts={"A": {"Complete": 10, "Truncated": 90},
                        "B": {"Complete": 40, "Truncated": 60}},
                labels=("Complete", "Truncated"), order=("A", "B"))
    check("contingency emits rates, chi2 and fisher",
          [row["test"] for row in table2.rows][-2:],
          ["chi_square", "fisher_exact"])
    check("contingency chi2 p < 0.001",
          float(table2.rows[-2]["p_value"]) < 1e-3, True)

    check("unit_class inversion",
          unit_class({"strand": "-", "len_reliable": "True",
                      "length_shifted": "False"}), "Inversion")
    check("unit_class length shift",
          unit_class({"strand": "+", "len_reliable": "True",
                      "length_shifted": "True"}), "Length shift")
    check("unit_class canonical",
          unit_class({"strand": "+", "len_reliable": "True",
                      "length_shifted": "False"}), "Canonical")
    check("unit_class unreliable",
          unit_class({"strand": "+", "len_reliable": "False",
                      "length_shifted": "True"}), "Unreliable")

    passed = sum(checks)
    print(f"  {passed}/{len(checks)} checks passed")
    return 0 if passed == len(checks) else 1


def main(argv: list[str] | None = None) -> int:
    """Run Stage 4A: write ``stats_cnv.tsv``, ``stats_sv.tsv``, summary report."""
    parser = argparse.ArgumentParser(
        description="Stage 4A -- rDNA CNV/QC (RQ1) and structural (RQ2) statistics")
    parser.add_argument("--units", type=Path, default=UNITS_TABLE)
    parser.add_argument("--arrays", type=Path, default=ARRAY_TABLE)
    parser.add_argument("--cnv", type=Path, default=CNV_TABLE)
    parser.add_argument("--out-dir", type=Path, default=config.TABLES_DIR)
    parser.add_argument("--self-test", action="store_true",
                        help="run the logic self-test and exit")
    args = parser.parse_args(argv)
    if args.self_test:
        return _self_test()

    units, arrays, cnv = load_tables(args.units, args.arrays, args.cnv)
    ids = sorted({row.get("run_id", "") for row in arrays} - {""})
    if len(ids) > 4:
        run_ids = f"{len(ids)} stage3 task dirs ({ids[0]} .. {ids[-1]})"
    else:
        run_ids = ",".join(ids)
    print(f"loaded units={len(units):,} arrays={len(arrays):,} cnv={len(cnv):,}")

    cnv_stats = StatTable()
    sv_stats = StatTable()
    rq1 = analyse_rq1(units, arrays, cnv, cnv_stats)
    qc = analyse_qc_rates(arrays, cnv_stats)
    rq2 = analyse_rq2(units, arrays, sv_stats)
    boundary = analyse_boundaries(units, arrays, sv_stats)

    n_cnv = cnv_stats.write(args.out_dir / STATS_CNV_TABLE.name)
    n_sv = sv_stats.write(args.out_dir / STATS_SV_TABLE.name)
    summary = render_summary(rq1, qc, rq2, boundary, cnv_stats.rows,
                             sv_stats.rows, run_ids)
    (args.out_dir / SUMMARY_TXT.name).write_text(summary + "\n")

    print(f"wrote {args.out_dir / STATS_CNV_TABLE.name} ({n_cnv} rows)")
    print(f"wrote {args.out_dir / STATS_SV_TABLE.name} ({n_sv} rows)")
    print(f"wrote {args.out_dir / SUMMARY_TXT.name} ({len(summary.splitlines())} lines)")
    return 0


if __name__ == "__main__":  # pragma: no cover - CLI entry point
    raise SystemExit(main())
