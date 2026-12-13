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
    * ``Complete``-array copy number per acrocentric chromosome, plus a
      sensitivity analysis over all 2,148 chromosome-assigned arrays
      (``Complete`` + ``Truncated``);
    * Kruskal-Wallis across HPRC superpopulations (AFR/AMR/EAS/EUR/SAS,
      ``unassigned`` excluded) and across chr13/14/15/21/22 (``Complete`` only),
      each followed by pairwise Mann-Whitney U with Benjamini-Hochberg FDR;
    * **hifiasm-only is the primary basis of every superpopulation test**
      (450 assigned haplotypes / 225 individuals; 452 / 226 including the two
      unassigned haplotypes of HG005).  The 10 verkko haplotypes stay in the
      cohort totals, assembler comparisons and chromosome/intra-array analyses,
      but are excluded here: 4/5 verkko individuals (8/10 haplotypes) are EUR
      and have almost no unplaced contigs, which would depress EUR unit counts;
    * hifiasm-only trio/hic ``Complete`` recovery (Fisher);
    * within-individual homologue correlation (Spearman) and ``pat`` vs ``mat``
      symmetry (Wilcoxon signed-rank), plus diploid CNV by biological sex;
    * ``Complete`` vs ``Truncated`` rates by chromosome, ``assembly_method``
      (hifiasm/verkko) and ``phasing`` (trio/hic) via chi-square / Fisher.

RQ2  intra-array structural heterogeneity
    * frequency of length-shifted units (``len_reliable`` and
      ``length_shifted``), split into contractions (< 43,838 bp) vs expansions
      (> 45,838 bp);
    * strand inversions (``strand == '-'``) and arrays with mixed strands;
    * chromosome/superpopulation tests on both classes; superpopulation
      inference uses **per-individual / per-haplotype shift rates** (unit-level
      counts stay descriptive to avoid pseudoreplication);
    * three array-position groups (``first_unit``, ``interior_unit``,
      ``last_unit``) -- first and interior share ``next_start`` and are tested
      against each other, while ``last_unit`` uses ``end - start`` and is never
      pooled into a "boundary" group;
    * ``45S`` core vs ``IGS`` (``unit_len - anchor_len``) variance
      decomposition (Levene / Mann-Whitney).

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
#: Every superpopulation-stratified analysis uses this assembler only.
#: verkko remains in cohort totals, assembler QC and chromosome/intra-array
#: analyses, but 4/5 verkko individuals (8/10 haplotypes) are EUR and have
#: almost no unplaced contigs, so pooling it would confound ancestry tests.
SUPERPOP_ASSEMBLY = "hifiasm"


def is_hifiasm(row: dict[str, str]) -> bool:
    """True when ``row['assembly_method']`` is ``hifiasm``."""
    return row.get("assembly_method") == SUPERPOP_ASSEMBLY


def hifiasm_only(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Rows whose ``assembly_method`` is ``hifiasm`` (superpopulation basis)."""
    return [row for row in rows if is_hifiasm(row)]


def superpop_scope_note(n_total: int, n_assigned: int, entity: str,
                        extra: str = "") -> str:
    """Provenance note for a hifiasm-only superpopulation omnibus row.

    ``n_a`` on that row is ``n_assigned`` (the sum of the five group sizes);
    ``n_total`` keeps the two unassigned hifiasm haplotypes / one individual
    visible so ``notes`` and ``n_a`` can never silently disagree.
    """
    note = (f"assembly_method={SUPERPOP_ASSEMBLY};unit={entity};"
            f"n_total={n_total};n_assigned={n_assigned};"
            f"n_unassigned={n_total - n_assigned};unassigned_excluded")
    return note + (f";{extra}" if extra else "")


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
    # The unbiased epsilon^2 estimator can be slightly negative when H < df;
    # truncate at zero so the effect column is a variance-explained measure.
    if np.isfinite(epsilon_sq):
        epsilon_sq = max(0.0, epsilon_sq)
    table.add(rq=rq, analysis=analysis, trait=trait, group_by=group_by,
              group_a="all", n_a=total_n, test="kruskal_wallis",
              statistic=h_stat, df=df, p_value=p_value, effect=epsilon_sq,
              notes=f"k={len(labels)};epsilon_squared_truncated_at_zero;{notes}")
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


def descriptive_rates(
    table: StatTable,
    *,
    rq: str,
    analysis: str,
    trait: str,
    group_by: str,
    counts: dict[str, dict[str, int]],
    labels: tuple[str, str],
    event: str,
    order: tuple[str, ...],
    notes: str = "",
) -> None:
    """Write per-group event rates as ``descriptive`` rows only.

    Used for the unit-level superpopulation table: units inside one haplotype
    are not independent, so a unit-level chi-square would be pseudoreplicated.
    Inference is done on per-individual / per-haplotype rates instead.
    """
    for label in order:
        bucket = counts.get(label, {})
        k = int(bucket.get(event, 0))
        n = int(sum(bucket.get(lab, 0) for lab in labels))
        if n == 0:
            continue
        lo, hi = wilson_ci(k, n)
        table.add(
            rq=rq, analysis=analysis, trait=trait, group_by=group_by,
            group_a=label, n_a=n, mean_a=k / n, test="descriptive",
            notes=f"{event}={k}/{n};rate={_fmt(100 * k / n, 3)}%;"
                  f"wilson95={_fmt(100 * lo, 3)}-{_fmt(100 * hi, 3)}%;"
                  f"descriptive_only;pseudoreplicated_units;{notes}",
        )


def fisher_pair(
    table: StatTable,
    *,
    rq: str,
    analysis: str,
    trait: str,
    group_by: str,
    counts: dict[str, dict[str, int]],
    labels: tuple[str, str],
    event: str,
    order: tuple[str, str],
    notes: str = "",
) -> dict[str, object]:
    """Two-sided Fisher exact test for a 2x2 group x label table."""
    a, b = order
    matrix = np.array([[counts[g].get(lab, 0) for lab in labels]
                       for g in (a, b)], dtype=int)
    n_a, n_b = int(matrix[0].sum()), int(matrix[1].sum())
    if matrix.sum() == 0 or n_a == 0 or n_b == 0:
        table.add(rq=rq, analysis=analysis, trait=trait, group_by=group_by,
                  group_a=a, group_b=b, n_a=n_a, n_b=n_b,
                  test="fisher_exact", notes="skipped: empty group;" + notes)
        return {"p": math.nan, "odds_ratio": math.nan}
    odds_ratio, p_value = stats.fisher_exact(matrix)
    table.add(
        rq=rq, analysis=analysis, trait=trait, group_by=group_by,
        group_a=a, group_b=b, n_a=n_a, n_b=n_b,
        mean_a=matrix[0, 0] / n_a, mean_b=matrix[1, 0] / n_b,
        test="fisher_exact", p_value=p_value, effect=odds_ratio,
        notes="two_sided_odds_ratio;" + notes,
    )
    return {"p": float(p_value), "odds_ratio": float(odds_ratio)}


def mannwhitney_pair(
    table: StatTable,
    *,
    rq: str,
    analysis: str,
    trait: str,
    group_by: str,
    a_label: str,
    b_label: str,
    a_values: list[float],
    b_values: list[float],
    notes: str = "",
) -> dict[str, object]:
    """One Mann-Whitney U row with Cliff's delta (no omnibus/pairs loop)."""
    a = np.asarray(a_values, dtype=float)
    b = np.asarray(b_values, dtype=float)
    if a.size == 0 or b.size == 0:
        table.add(rq=rq, analysis=analysis, trait=trait, group_by=group_by,
                  group_a=a_label, group_b=b_label, n_a=int(a.size),
                  n_b=int(b.size), test="mann_whitney_u",
                  notes="skipped: empty group;" + notes)
        return {"p": math.nan, "U": math.nan, "cliffs_delta": math.nan}
    u_stat, p_value = stats.mannwhitneyu(a, b, alternative="two-sided")
    delta = 2.0 * u_stat / (len(a) * len(b)) - 1.0
    table.add(
        rq=rq, analysis=analysis, trait=trait, group_by=group_by,
        group_a=a_label, group_b=b_label, n_a=int(a.size), n_b=int(b.size),
        mean_a=float(a.mean()), mean_b=float(b.mean()),
        median_a=float(np.median(a)), median_b=float(np.median(b)),
        test="mann_whitney_u", statistic=u_stat, p_value=p_value,
        effect=delta, notes="cliffs_delta;two_sided;" + notes,
    )
    return {"p": float(p_value), "U": float(u_stat),
            "cliffs_delta": float(delta)}


def entity_shift_counts(
    units: list[dict[str, str]],
    key_func,
) -> tuple[dict[str, list[int]], dict[str, dict[str, str]]]:
    """``{entity: [n_shifted, n_reliable]}`` + one metadata row per entity."""
    counts: dict[str, list[int]] = defaultdict(lambda: [0, 0])
    meta: dict[str, dict[str, str]] = {}
    for unit in units:
        if not is_reliable(unit):
            continue
        key = key_func(unit)
        counts[key][1] += 1
        counts[key][0] += int(is_shifted(unit))
        meta.setdefault(key, unit)
    return dict(counts), meta


def add_rate_analysis(
    table: StatTable,
    *,
    rq: str,
    analysis: str,
    trait: str,
    counts: dict[str, list[int]],
    meta: dict[str, dict[str, str]],
    order: tuple[str, ...],
    entity_label: str,
    notes: str = "",
) -> dict[str, object]:
    """Per-entity shift rates by superpopulation: descriptives + KW + pairs.

    ``n_a`` on the omnibus row is the number of *assigned* entities (the sum
    of the five group sizes).  ``n_total``/``n_assigned`` in the note make the
    two unassigned hifiasm haplotypes / one individual explicit instead of
    silently disagreeing with ``n_a``.
    """
    groups: dict[str, list[float]] = {pop: [] for pop in order}
    totals: dict[str, list[int]] = {pop: [0, 0] for pop in order}
    for key, (n_shifted, n_reliable) in counts.items():
        pop = meta[key].get("superpopulation", "")
        if pop not in groups or n_reliable <= 0:
            continue
        groups[pop].append(n_shifted / n_reliable)
        totals[pop][0] += n_shifted
        totals[pop][1] += n_reliable
    n_total = len(counts)
    n_assigned = sum(len(values) for values in groups.values())
    for pop in order:
        values = groups[pop]
        if not values:
            continue
        d = describe(values)
        table.add(
            rq=rq, analysis=analysis, trait=trait,
            group_by="superpopulation", group_a=pop, n_a=d["n"],
            mean_a=d["mean"], median_a=d["median"], test="descriptive",
            notes=f"rate=n_shifted/n_reliable;entity={entity_label};"
                  f"pooled_units={totals[pop][0]}/{totals[pop][1]};"
                  f"sd={_fmt(d['sd'])};q1={_fmt(d['q1'])};q3={_fmt(d['q3'])};"
                  f"{notes}",
        )
    result = kruskal_pairwise(
        table, rq=rq, analysis=analysis, trait=trait,
        group_by="superpopulation", groups=groups, order=order,
        notes=f"rate=n_shifted/n_reliable;entity={entity_label};"
              f"n_total={n_total};n_assigned={n_assigned};"
              f"n_unassigned={n_total - n_assigned};"
              f"unassigned_excluded;{notes}",
    )
    result["groups"] = groups
    result["totals"] = totals
    result["n_entities_total"] = n_total
    result["n_entities_assigned"] = n_assigned
    return result


def array_position(unit: dict[str, str]) -> str:
    """``first_unit`` / ``interior_unit`` / ``last_unit`` / ``single_unit``."""
    n_units = int(unit["array_n_units"])
    index = int(unit["unit_index"])
    if n_units < 2:
        return "single_unit"
    if index == 0:
        return "first_unit"
    if index == n_units - 1:
        return "last_unit"
    return "interior_unit"


def core_igs_values(
    units: list[dict[str, str]],
) -> tuple[list[float], list[float], dict[str, int]]:
    """Paired ``45S`` anchor and ``IGS = unit_len - anchor_len`` lengths.

    Only reliable units with a non-negative IGS length enter the decomposition.
    """
    anchor: list[float] = []
    igs: list[float] = []
    n_unreliable = 0
    n_negative = 0
    for unit in units:
        if not is_reliable(unit):
            n_unreliable += 1
            continue
        anchor_len = int(unit["anchor_len"])
        igs_len = int(unit["unit_len"]) - anchor_len
        if igs_len < 0:
            n_negative += 1
            continue
        anchor.append(anchor_len)
        igs.append(igs_len)
    return anchor, igs, {"n_unreliable": n_unreliable,
                         "n_negative_igs": n_negative}


def analyse_core_igs(units: list[dict[str, str]],
                     table: StatTable) -> dict[str, object]:
    """``45S`` core vs ``IGS`` variance decomposition (RQ2)."""
    anchor, igs, counts = core_igs_values(units)
    common = ("len_reliable=True;igs_len>=0;unit=unit;"
              "igs_len=unit_len-anchor_len;"
              "paired_components_from_same_unit;"
              "independence_assumption_violated;descriptive_only")
    d_anchor = table.describe(
        rq="RQ2", analysis="core_igs_variance", trait="anchor_len_45s",
        group_by="component", label="45S_core", values=anchor,
        notes=common + ";transcribed_region")
    d_igs = table.describe(
        rq="RQ2", analysis="core_igs_variance", trait="igs_len",
        group_by="component", label="IGS", values=igs,
        notes=common + ";intergenic_spacer")
    result: dict[str, object] = {"anchor": d_anchor, "igs": d_igs,
                                 **counts}
    if len(anchor) > 1 and len(igs) > 1:
        lev_stat, lev_p = stats.levene(anchor, igs, center="median")
        var_a = float(np.var(anchor, ddof=1))
        var_i = float(np.var(igs, ddof=1))
        ratio = var_i / var_a if var_a > 0 else math.nan
        table.add(
            rq="RQ2", analysis="core_igs_variance",
            trait="anchor_vs_igs_variance", group_by="component",
            group_a="45S_core", group_b="IGS", n_a=len(anchor),
            n_b=len(igs), test="levene", statistic=lev_stat,
            p_value=lev_p, effect=ratio,
            notes=f"center=median;effect=variance_ratio_IGS_over_45S;"
                  f"var_45S={_fmt(var_a)};var_IGS={_fmt(var_i)};{common}",
        )
        result["levene"] = {"statistic": float(lev_stat),
                            "p": float(lev_p), "variance_ratio": ratio,
                            "var_45s": var_a, "var_igs": var_i}
    result["mwu"] = mannwhitney_pair(
        table, rq="RQ2", analysis="core_igs_variance",
        trait="component_length", group_by="component",
        a_label="45S_core", b_label="IGS", a_values=anchor, b_values=igs,
        notes="distribution_comparison_not_a_variance_test;" + common)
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
            "sex": first.get("sex", ""),
            "phasing": first.get("phasing", ""),
            "assembly_method": first.get("assembly_method", ""),
            "n_haplotypes": len(haps),
            "n_units": sum(int(row["n_units"]) for row in rows),
            "n_units_complete": sum(int(row["n_units_complete"]) for row in rows),
            "n_arrays": sum(int(row["n_arrays"]) for row in rows),
            "n_arrays_complete": sum(int(row["n_arrays_complete"]) for row in rows),
        })
    return out


def paired_haplotypes(
    haplotype_rows: list[dict[str, str]],
) -> list[tuple[str, dict[str, str], dict[str, str], dict[str, str]]]:
    """``(sample_id, hap1_row, hap2_row, metadata_row)`` for complete pairs."""
    per_sample: dict[str, dict[str, dict[str, str]]] = defaultdict(dict)
    meta: dict[str, dict[str, str]] = {}
    for row in haplotype_rows:
        per_sample[row["sample_id"]][row["hap"]] = row
        meta.setdefault(row["sample_id"], row)
    pairs = []
    for sample in sorted(per_sample):
        haps = per_sample[sample]
        if "hap1" in haps and "hap2" in haps:
            pairs.append((sample, haps["hap1"], haps["hap2"], meta[sample]))
    return pairs


def analyse_homologs(haplotype_rows: list[dict[str, str]],
                     table: StatTable) -> dict[str, object]:
    """Within-individual homologue correlation and parent-of-origin symmetry.

    ``hap1`` is the paternal haplotype (``pat``) and ``hap2`` the maternal one
    (``mat``) in the trio-phased cohort; Hi-C-phased samples have no parental
    origin, so they test a plain ``hap1`` vs ``hap2`` symmetry instead.
    """
    pairs = paired_haplotypes(haplotype_rows)
    hifiasm = [pair for pair in pairs
               if pair[1]["assembly_method"] == "hifiasm"
               and pair[2]["assembly_method"] == "hifiasm"]
    result: dict[str, object] = {
        "n_pairs": len(pairs), "n_pairs_hifiasm": len(hifiasm),
        "spearman": {}, "wilcoxon": {},
    }

    def add_spearman(subset, label: str, note: str) -> dict[str, object]:
        x = [float(h1["n_units"]) for _s, h1, _h2, _m in subset]
        y = [float(h2["n_units"]) for _s, _h1, h2, _m in subset]
        if len(x) >= 3 and (len(set(x)) > 1 or len(set(y)) > 1):
            rho, p_value = stats.spearmanr(x, y)
        else:
            rho, p_value = math.nan, math.nan
        table.add(
            rq="RQ1", analysis="homolog_cnv_correlation",
            trait="haploid_total_cnv", group_by="cohort_subset",
            group_a=label, group_b="hap1_vs_hap2", n_a=len(x), n_b=len(y),
            mean_a=describe(x)["mean"], mean_b=describe(y)["mean"],
            median_a=describe(x)["median"], median_b=describe(y)["median"],
            test="spearman", statistic=rho, p_value=p_value, effect=rho,
            notes=f"spearman_rho;n_pairs={len(x)};{note}",
        )
        return {"rho": float(rho), "p": float(p_value), "n": len(x)}

    def add_wilcoxon(subset, phasing: str, a_label: str, b_label: str,
                     note: str) -> dict[str, object]:
        x = np.array([float(h1["n_units"]) for _s, h1, _h2, _m in subset])
        y = np.array([float(h2["n_units"]) for _s, _h1, h2, _m in subset])
        n_pairs = len(x)
        diff = x - y
        nonzero = diff != 0
        n_nonzero = int(nonzero.sum())
        if n_pairs == 0 or n_nonzero == 0:
            table.add(
                rq="RQ1", analysis="homolog_cnv_wilcoxon",
                trait="haploid_total_cnv", group_by="phasing",
                group_a=a_label, group_b=b_label, n_a=n_pairs, n_b=n_pairs,
                test="wilcoxon_signed_rank",
                notes=f"skipped: {'empty cohort' if n_pairs == 0 else 'all differences zero'};"
                      f"n_pairs={n_pairs};{note}",
            )
            return {"p": math.nan, "statistic": math.nan,
                    "rank_biserial": math.nan, "n": n_pairs}
        stat, p_value = stats.wilcoxon(x, y, alternative="two-sided",
                                       zero_method="wilcox")
        ranks = stats.rankdata(np.abs(diff[nonzero]))
        w_plus = float(ranks[diff[nonzero] > 0].sum())
        w_minus = float(ranks[diff[nonzero] < 0].sum())
        rank_biserial = ((w_plus - w_minus) / (w_plus + w_minus)
                         if (w_plus + w_minus) else math.nan)
        table.add(
            rq="RQ1", analysis="homolog_cnv_wilcoxon",
            trait="haploid_total_cnv", group_by="phasing",
            group_a=a_label, group_b=b_label, n_a=n_pairs, n_b=n_pairs,
            mean_a=float(x.mean()), mean_b=float(y.mean()),
            median_a=float(np.median(x)), median_b=float(np.median(y)),
            test="wilcoxon_signed_rank", statistic=stat, p_value=p_value,
            effect=rank_biserial,
            notes=f"rank_biserial;n_pairs={n_pairs};n_nonzero={n_nonzero};"
                  f"zero_method=wilcox;{note}",
        )
        return {"p": float(p_value), "statistic": float(stat),
                "rank_biserial": float(rank_biserial), "n": n_pairs}

    result["spearman"]["all"] = add_spearman(
        pairs, "all_individuals", "N=231;hap1_vs_hap2;unit=individual")
    result["spearman"]["hifiasm"] = add_spearman(
        hifiasm, "hifiasm_only", "assembly_method=hifiasm;N=226;"
                                  "hap1_vs_hap2;unit=individual")
    trio = [pair for pair in pairs if pair[3]["phasing"] == "trio"]
    hic = [pair for pair in pairs if pair[3]["phasing"] == "hic"]
    result["wilcoxon"]["trio"] = add_wilcoxon(
        trio, "trio", "pat(hap1)", "mat(hap2)",
        "phasing=trio;pat=hap1;mat=hap2;unit=individual")
    result["wilcoxon"]["hic"] = add_wilcoxon(
        hic, "hic", "hap1", "hap2",
        "phasing=hic;no_parental_origin;unit=individual")
    result["n_trio"] = len(trio)
    result["n_hic"] = len(hic)
    return result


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

    # ---- superpopulation basis: hifiasm only -------------------------------
    # verkko is deliberately excluded from *every* superpopulation-stratified
    # test (CNV, QC rates and length-shift rates): 4/5 verkko individuals
    # (8/10 haplotypes) are EUR and have almost no unplaced contigs, which
    # artificially depresses EUR total unit counts.  It remains in cohort
    # totals, assembler comparisons and chromosome/intra-array analyses.
    haplo_hif = hifiasm_only(haplo)
    diplo_hif = hifiasm_only(diplo)
    assigned_hif_haps = _superpop_rows(haplo_hif)
    assigned_hif_indivs = _superpop_rows(diplo_hif)
    n_hif_haps = len(haplo_hif)
    n_hif_indivs = len(diplo_hif)
    n_assigned_haps = len(assigned_hif_haps)
    n_assigned_indivs = len(assigned_hif_indivs)
    result.update(
        n_hifiasm_haplotypes=n_hif_haps,
        n_hifiasm_individuals=n_hif_indivs,
        n_superpop_haplotypes=n_assigned_haps,
        n_superpop_individuals=n_assigned_indivs,
        n_superpop_unassigned_haplotypes=n_hif_haps - n_assigned_haps,
        n_superpop_unassigned_individuals=n_hif_indivs - n_assigned_indivs,
    )

    # ---- superpopulation summary table (hifiasm only) ----------------------
    superpop_stats = []
    for pop in SUPERPOPS:
        haps = [row for row in assigned_hif_haps
                if row["superpopulation"] == pop]
        indivs = [row for row in assigned_hif_indivs
                  if row["superpopulation"] == pop]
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

    # ---- Kruskal-Wallis: superpopulations (hifiasm only) -------------------
    # n_a on each omnibus row is n_assigned (450 / 225); notes carry n_total
    # (452 / 226) so the two unassigned hifiasm haplotypes stay explicit.
    result["kw_haploid_superpop"] = kruskal_pairwise(
        table, rq="RQ1", analysis="cnv_superpopulation",
        trait="haploid_total_cnv", group_by="superpopulation",
        groups=groups_by(assigned_hif_haps, "superpopulation", "n_units"),
        order=SUPERPOPS,
        notes=superpop_scope_note(n_hif_haps, n_assigned_haps, "haplotype",
                                  "total_cnv"))
    result["kw_diploid_superpop"] = kruskal_pairwise(
        table, rq="RQ1", analysis="cnv_superpopulation",
        trait="diploid_total_cnv", group_by="superpopulation",
        groups=groups_by(assigned_hif_indivs, "superpopulation", "n_units"),
        order=SUPERPOPS,
        notes=superpop_scope_note(n_hif_indivs, n_assigned_indivs,
                                  "individual", "derived_from=haplotype"))
    result["kw_haploid_complete_superpop"] = kruskal_pairwise(
        table, rq="RQ1", analysis="cnv_superpopulation_complete_only",
        trait="haploid_complete_cnv", group_by="superpopulation",
        groups=groups_by(assigned_hif_haps, "superpopulation",
                         "n_units_complete"),
        order=SUPERPOPS,
        notes=superpop_scope_note(n_hif_haps, n_assigned_haps, "haplotype",
                                  "Complete_arrays_only"))

    # ---- Kruskal-Wallis: acrocentric chromosomes (Complete only) ----------
    # Chromosome-level analyses intentionally keep every assembler.
    result["kw_complete_chr"] = kruskal_pairwise(
        table, rq="RQ1", analysis="cnv_chromosome_complete_only",
        trait="complete_array_cnv", group_by="chr",
        groups=groups_by([row for row in complete if row["chr"] in ACRO],
                         "chr", "n_units"),
        order=ACRO, notes="status=Complete;unit=array;unassigned_excluded;"
                          "all_assemblers")
    result["kw_haplotype_chr_complete"] = kruskal_pairwise(
        table, rq="RQ1", analysis="cnv_chromosome_complete_only",
        trait="haplotype_chr_complete_cnv", group_by="chr",
        groups=groups_by([row for row in cnv if row["scope"] == "haplotype_chr"
                          and row["chr"] in ACRO], "chr", "n_units_complete"),
        order=ACRO, notes="scope=haplotype_chr;n_units_complete;"
                          "unit=haplotype-chromosome;zeros_included;"
                          "all_assemblers")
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
                          "unit=haplotype-chromosome;all_assemblers")

    # ---- sensitivity: all chromosome-assigned arrays, no Complete filter ---
    assigned_arrays = [row for row in arrays if row["chr"] in ACRO]
    result["n_assigned_arrays_all_status"] = len(assigned_arrays)
    result["kw_all_assigned_chr"] = kruskal_pairwise(
        table, rq="RQ1", analysis="cnv_chromosome_all_assigned_sensitivity",
        trait="array_cnv_all_assigned", group_by="chr",
        groups=groups_by(assigned_arrays, "chr", "n_units"),
        order=ACRO,
        notes=f"status=Complete+Truncated;unit=array;n={len(assigned_arrays)};"
              "unassigned_excluded;sensitivity_no_Complete_flank_filter")

    # ---- biological sex ----------------------------------------------------
    sex_values = {
        sex: [int(row["n_units"]) for row in diplo if row["sex"] == sex]
        for sex in ("female", "male")
    }
    for sex, values in sex_values.items():
        table.describe(
            rq="RQ1", analysis="cnv_by_sex", trait="diploid_total_cnv",
            group_by="sex", label=sex, values=values,
            notes="unit=individual;derived_from=haplotype;"
                  "sex_from_hprc_metadata")
    result["sex_mwu"] = mannwhitney_pair(
        table, rq="RQ1", analysis="cnv_by_sex", trait="diploid_total_cnv",
        group_by="sex", a_label="female", b_label="male",
        a_values=sex_values["female"], b_values=sex_values["male"],
        notes="unit=individual;derived_from=haplotype;"
              "sex_from_hprc_metadata")

    # ---- within-individual homologues (RQ1) --------------------------------
    result["homologs"] = analyse_homologs(haplo, table)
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

    # Superpopulation QC is hifiasm-only, exactly like the CNV and RQ2
    # superpopulation tests.  Unassigned arrays (HG005, 95 arrays) are counted
    # in n_total but excluded from the five-population table.
    hif_arrays = hifiasm_only(arrays)
    by_superpop = {pop: {"Complete": 0, "Truncated": 0} for pop in SUPERPOPS}
    for row in hif_arrays:
        if row["superpopulation"] in by_superpop:
            by_superpop[row["superpopulation"]][row["status"]] += 1
    n_superpop_arrays = sum(sum(counts.values())
                            for counts in by_superpop.values())
    result.update(chr_all=chr_all, chr_acro=chr_acro, by_method=by_method,
                  by_phasing=by_phasing, by_superpop=by_superpop,
                  n_hifiasm_arrays=len(hif_arrays),
                  n_superpop_arrays=n_superpop_arrays)

    contingency(table, rq="RQ1", analysis="qc_status_by_chromosome",
                trait="array_status", group_by="chr", counts=chr_all,
                labels=("Complete", "Truncated"), order=chr_order,
                notes=note + ";all_assemblers")
    contingency(table, rq="RQ1", analysis="qc_status_by_chromosome_assigned",
                trait="array_status", group_by="chr", counts=chr_acro,
                labels=("Complete", "Truncated"), order=ACRO,
                notes=note + ";acrocentric_unassigned_excluded;all_assemblers")
    contingency(table, rq="RQ1", analysis="qc_status_by_assembly_method",
                trait="array_status", group_by="assembly_method",
                counts=by_method, labels=("Complete", "Truncated"),
                notes=note + ";all_assemblers;assembler_comparison")
    contingency(table, rq="RQ1", analysis="qc_status_by_phasing",
                trait="array_status", group_by="phasing", counts=by_phasing,
                labels=("Complete", "Truncated"),
                notes=note + ";all_assemblers;confounded_by_assembly_method")
    contingency(
        table, rq="RQ1", analysis="qc_status_by_superpopulation",
        trait="array_status", group_by="superpopulation",
        counts=by_superpop, labels=("Complete", "Truncated"),
        order=SUPERPOPS,
        notes=note + ";" + superpop_scope_note(
            len(hif_arrays), n_superpop_arrays, "array",
            "Complete_array_recovery"))

    # Sensitivity: does the chromosome QC contrast change without verkko?
    # (It does not drive the conclusion, but the row makes the check auditable.)
    chr_acro_hif = {
        chrom: {"Complete": 0, "Truncated": 0} for chrom in ACRO
    }
    for row in hif_arrays:
        if row["chr"] in chr_acro_hif:
            chr_acro_hif[row["chr"]][row["status"]] += 1
    result["chr_acro_hifiasm"] = chr_acro_hif
    contingency(
        table, rq="RQ1",
        analysis="qc_status_by_chromosome_assigned_hifiasm_only",
        trait="array_status", group_by="chr", counts=chr_acro_hif,
        labels=("Complete", "Truncated"), order=ACRO,
        notes=note + ";acrocentric_unassigned_excluded;"
              "assembly_method=hifiasm;sensitivity_for_assembly_confounding")

    # hifiasm-only phasing comparison: verkko is 8/10 hic and collapses arrays,
    # so the pooled trio/hic recovery contrast is partly an assembly contrast.
    by_phasing_hif: dict[str, dict[str, int]] = {
        "trio": {"Complete": 0, "Truncated": 0},
        "hic": {"Complete": 0, "Truncated": 0},
    }
    for row in arrays:
        if row["assembly_method"] != "hifiasm":
            continue
        bucket = by_phasing_hif.setdefault(
            row["phasing"], {"Complete": 0, "Truncated": 0})
        bucket[row["status"]] = bucket.get(row["status"], 0) + 1
    by_phasing_hif = {key: by_phasing_hif[key] for key in ("trio", "hic")}
    result["by_phasing_hifiasm"] = by_phasing_hif
    contingency(
        table, rq="RQ1", analysis="qc_status_by_phasing_hifiasm_only",
        trait="array_status", group_by="phasing", counts=by_phasing_hif,
        labels=("Complete", "Truncated"), order=("trio", "hic"),
        notes=note + ";assembly_method=hifiasm;fisher_exact_2x2")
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
    # ---- per-chromosome / per-assembler / per-phasing shift rates ----------
    # These stay cohort-wide (all assemblers), as required for the assembler
    # comparison and chromosome/intra-array analyses.  Unit-level p-values are
    # descriptive: units inside one haplotype are not independent.
    chr_order = ACRO + (ACRO_LABEL,)
    by_chr = {chrom: {"Length shift": 0, "Canonical": 0} for chrom in chr_order}
    by_chr_hif = {chrom: {"Length shift": 0, "Canonical": 0} for chrom in ACRO}
    by_superpop = {pop: {"Length shift": 0, "Canonical": 0} for pop in SUPERPOPS}
    by_method: dict[str, dict[str, int]] = {}
    by_phasing: dict[str, dict[str, int]] = {}
    by_phasing_hif: dict[str, dict[str, int]] = {}
    reliable_hif = [unit for unit in reliable if is_hifiasm(unit)]
    for unit in reliable:
        moved = "Length shift" if is_shifted(unit) else "Canonical"
        if unit["chr"] in by_chr:
            by_chr[unit["chr"]][moved] += 1
        by_method.setdefault(unit["assembly_method"],
                             {"Length shift": 0, "Canonical": 0})[moved] += 1
        by_phasing.setdefault(unit["phasing"],
                              {"Length shift": 0, "Canonical": 0})[moved] += 1
        if not is_hifiasm(unit):
            continue
        if unit["chr"] in by_chr_hif:
            by_chr_hif[unit["chr"]][moved] += 1
        if unit["superpopulation"] in by_superpop:
            by_superpop[unit["superpopulation"]][moved] += 1
        by_phasing_hif.setdefault(unit["phasing"],
                                  {"Length shift": 0, "Canonical": 0})[moved] += 1
    n_hif_units = len(reliable_hif)
    n_superpop_units = sum(sum(counts.values())
                           for counts in by_superpop.values())
    hif_hap_tags = {u["tag"] for u in reliable_hif}
    hif_samples = {u["sample_id"] for u in reliable_hif}
    assigned_hif_hap_tags = {u["tag"] for u in reliable_hif
                             if u["superpopulation"] in SUPERPOPS}
    assigned_hif_samples = {u["sample_id"] for u in reliable_hif
                            if u["superpopulation"] in SUPERPOPS}
    result.update(by_chr=by_chr, by_superpop=by_superpop, by_method=by_method,
                  by_phasing=by_phasing, by_chr_hifiasm=by_chr_hif,
                  by_phasing_hifiasm=by_phasing_hif,
                  n_hifiasm_reliable_units=n_hif_units,
                  n_superpop_reliable_units=n_superpop_units,
                  n_hifiasm_reliable_haplotypes=len(hif_hap_tags),
                  n_superpop_reliable_haplotypes=len(assigned_hif_hap_tags),
                  n_hifiasm_reliable_individuals=len(hif_samples),
                  n_superpop_reliable_individuals=len(assigned_hif_samples))
    note = ("unit=unit;len_reliable_only;"
            "units_within_haplotype_not_independent;descriptive_only")
    contingency(table, rq="RQ2", analysis="shift_by_chromosome",
                trait="length_shifted", group_by="chr", counts=by_chr,
                labels=("Length shift", "Canonical"), order=chr_order,
                notes=note + ";all_assemblers")
    contingency(table, rq="RQ2", analysis="shift_by_chromosome_assigned",
                trait="length_shifted", group_by="chr",
                counts={chrom: by_chr[chrom] for chrom in ACRO},
                labels=("Length shift", "Canonical"), order=ACRO,
                notes=note + ";acrocentric_unassigned_excluded;all_assemblers")
    contingency(
        table, rq="RQ2",
        analysis="shift_by_chromosome_assigned_hifiasm_only",
        trait="length_shifted", group_by="chr", counts=by_chr_hif,
        labels=("Length shift", "Canonical"), order=ACRO,
        notes=note + ";acrocentric_unassigned_excluded;"
              "assembly_method=hifiasm;sensitivity_for_assembly_confounding")
    # Unit-level superpopulation counts stay descriptive: units within one
    # haplotype/individual are not independent, so a unit-level chi-square is
    # pseudoreplicated.  Inference uses per-entity rates below.  The table is
    # hifiasm-only, matching every other superpopulation analysis.
    descriptive_rates(
        table, rq="RQ2", analysis="shift_by_superpopulation",
        trait="length_shifted", group_by="superpopulation",
        counts=by_superpop, labels=("Length shift", "Canonical"),
        event="Length shift", order=SUPERPOPS,
        notes=note + f";assembly_method={SUPERPOP_ASSEMBLY};"
              f"n_total_units={n_hif_units};n_assigned_units={n_superpop_units};"
              f"n_total_haplotypes={len(hif_hap_tags)};"
              f"n_assigned_haplotypes={len(assigned_hif_hap_tags)};"
              f"n_total_individuals={len(hif_samples)};"
              f"n_assigned_individuals={len(assigned_hif_samples)};"
              "unassigned_excluded;"
              "use_per_individual_or_per_haplotype_rate_tests")
    contingency(table, rq="RQ2", analysis="shift_by_assembly_method",
                trait="length_shifted", group_by="assembly_method",
                counts=by_method, labels=("Length shift", "Canonical"),
                notes=note + ";all_assemblers;assembler_comparison")
    contingency(table, rq="RQ2", analysis="shift_by_phasing",
                trait="length_shifted", group_by="phasing",
                counts=by_phasing, labels=("Length shift", "Canonical"),
                notes=note + ";all_assemblers;confounded_by_assembly_method")
    contingency(
        table, rq="RQ2", analysis="shift_by_phasing_hifiasm_only",
        trait="length_shifted", group_by="phasing",
        counts=by_phasing_hif, labels=("Length shift", "Canonical"),
        order=("trio", "hic"),
        notes=note + ";assembly_method=hifiasm;"
              "sensitivity_for_assembly_confounding")

    # ---- pseudoreplication-free superpopulation tests ----------------------
    # One rate per individual (n_shifted/n_reliable over both haplotypes) and
    # one per haplotype; the entity, not the unit, is the independent sample.
    # Both use hifiasm only, matching the other superpopulation analyses.
    rate_tests: dict[str, object] = {}
    rate_specs = (
        ("individual", lambda u: u["sample_id"],
         "shift_rate_superpopulation_per_individual",
         "individual_shift_rate"),
        ("haplotype", lambda u: u["tag"],
         "shift_rate_superpopulation_per_haplotype",
         "haplotype_shift_rate"),
    )
    for entity, key_func, analysis, trait in rate_specs:
        counts, meta = entity_shift_counts(reliable_hif, key_func)
        rate_tests[entity] = add_rate_analysis(
            table, rq="RQ2", analysis=analysis, trait=trait,
            counts=counts, meta=meta, order=SUPERPOPS,
            entity_label=entity,
            notes=f"scope=all_reliable_units;"
                  f"assembly_method={SUPERPOP_ASSEMBLY}")
        rate_tests[entity]["n_entities"] = \
            rate_tests[entity]["n_entities_assigned"]

    complete_reliable = [unit for unit in reliable_hif
                         if unit["status"] == "Complete"]
    for entity, key_func, analysis, trait in rate_specs:
        counts, meta = entity_shift_counts(complete_reliable, key_func)
        key = f"{entity}_complete_only"
        rate_tests[key] = add_rate_analysis(
            table, rq="RQ2",
            analysis=f"{analysis}_complete_only",
            trait=f"{trait}_complete_only",
            counts=counts, meta=meta, order=SUPERPOPS,
            entity_label=entity,
            notes=f"scope=Complete_arrays_only;any_chromosome;"
                  f"assembly_method={SUPERPOP_ASSEMBLY};"
                  "entities_without_a_reliable_Complete_unit_excluded")
        rate_tests[key]["n_entities"] = \
            rate_tests[key]["n_entities_assigned"]
    result["rate_tests"] = rate_tests
    result["n_complete_reliable_units"] = len(complete_reliable)

    # ---- 45S core vs IGS variance decomposition ----------------------------
    result["core_igs"] = analyse_core_igs(units, table)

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
    """Array-position shift analysis with the length-estimator artifact removed.

    ``first_unit`` and ``interior_unit`` both use ``next_start`` spacing, so
    they are directly comparable.  ``last_unit`` uses ``end - start`` (the
    final RDNA interval is stretched through the IGS), which artificially
    inflates its shift rate (65.2 % vs 23.6 %); it is therefore reported as its
    own group and is **never pooled** with first units as a single "boundary".
    The valid edge test is ``first_unit`` vs ``interior_unit`` (Fisher exact
    for shift rate, Mann-Whitney U for ``|dev_from_canonical|``).
    """
    ctx = units_with_context(units, arrays)
    usable = [unit for unit in ctx
              if is_reliable(unit) and int(unit["array_n_units"]) >= 2]
    positions: dict[str, list[dict[str, str]]] = {
        "first_unit": [], "interior_unit": [], "last_unit": [],
    }
    for unit in usable:
        positions[array_position(unit)].append(unit)
    order = ("first_unit", "interior_unit", "last_unit")
    counts = {
        label: {
            "Length shift": sum(1 for u in positions[label] if is_shifted(u)),
            "Canonical": sum(1 for u in positions[label]
                             if not is_shifted(u)),
        }
        for label in order
    }
    methods = {
        label: "+".join(sorted({u["len_method"] for u in positions[label]}))
        for label in order
    }
    # Guard the length-estimator contract.  If Stage 3 ever changes how an
    # edge unit is measured, fail loudly instead of silently pooling the
    # end-start artifact with the comparable next_start units.
    expected_method = {
        "first_unit": "next_start",
        "interior_unit": "next_start",
        "last_unit": "end_minus_start",
    }
    for label, expected in expected_method.items():
        if positions[label] and methods[label] != expected:
            raise ValueError(
                f"{label}: unexpected len_method {methods[label]!r}, "
                f"expected {expected!r}; refusing to pool length estimators")
    common = ("arrays_with_ge2_units;len_reliable_only;unit=unit;"
              "estimator_guard=passed")
    for label in order:
        table.describe(
            rq="RQ2", analysis="shift_at_array_position", trait="unit_len",
            group_by="unit_position", label=label,
            values=[int(u["unit_len"]) for u in positions[label]],
            notes=f"{common};len_method={methods[label]}")
    descriptive_rates(
        table, rq="RQ2", analysis="shift_at_array_position",
        trait="length_shifted", group_by="unit_position", counts=counts,
        labels=("Length shift", "Canonical"), event="Length shift",
        order=order,
        notes=common + ";first_and_interior_use_next_start;"
              "last_unit_uses_end_minus_start")
    table.add(
        rq="RQ2", analysis="shift_at_array_position",
        trait="length_estimator_note", group_by="unit_position",
        group_a="last_unit", n_a=len(positions["last_unit"]),
        test="descriptive",
        notes="last_unit uses end_minus_start (final RDNA interval is "
              "stretched through the IGS); first_unit and interior_unit use "
              "next_start; NEVER pool first+last as a single boundary group")
    for label in order:
        n = len(positions[label])
        shifted_n = counts[label]["Length shift"]
        table.add(
            rq="RQ2", analysis="shift_at_array_position",
            trait="position_share", group_by="unit_position",
            group_a=label, n_a=n,
            mean_a=(shifted_n / n if n else math.nan), test="descriptive",
            notes=f"shifted={shifted_n}/{n};"
                  f"rate={_fmt(100 * shifted_n / n if n else math.nan, 3)}%;"
                  f"{common};len_method={methods[label]}")

    comparable = {"first_unit": counts["first_unit"],
                  "interior_unit": counts["interior_unit"]}
    fisher = fisher_pair(
        table, rq="RQ2", analysis="shift_first_vs_interior_unit",
        trait="length_shifted", group_by="unit_position", counts=comparable,
        labels=("Length shift", "Canonical"), event="Length shift",
        order=("first_unit", "interior_unit"),
        notes="both_use_next_start;same_length_estimator;" + common)
    deviation = mannwhitney_pair(
        table, rq="RQ2", analysis="deviation_first_vs_interior_unit",
        trait="abs_dev_from_canonical", group_by="unit_position",
        a_label="first_unit", b_label="interior_unit",
        a_values=[abs(int(u["dev_from_canonical"]))
                  for u in positions["first_unit"]],
        b_values=[abs(int(u["dev_from_canonical"]))
                  for u in positions["interior_unit"]],
        notes="both_use_next_start;same_length_estimator;" + common)
    return {
        "counts": counts,
        "methods": methods,
        "n_first": len(positions["first_unit"]),
        "n_interior": len(positions["interior_unit"]),
        "n_last": len(positions["last_unit"]),
        "fisher": fisher,
        "deviation_mwu": deviation,
    }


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
        "kw_all_assigned_chr": "cnv_chromosome_all_assigned_sensitivity",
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
    add(f"cohort haplotypes    : {_int(rq1['n_haplotypes'])} "
        f"(hifiasm {_int(rq1['n_hifiasm_haplotypes'])}, verkko "
        f"{_int(rq1['n_haplotypes'] - rq1['n_hifiasm_haplotypes'])})")
    add(f"cohort individuals   : {_int(rq1['n_individuals'])} "
        f"(hifiasm {_int(rq1['n_hifiasm_individuals'])}, verkko "
        f"{_int(rq1['n_individuals'] - rq1['n_hifiasm_individuals'])})")
    add(f"tandem arrays        : {_int(rq1['n_arrays'])} "
        f"({_int(rq1['n_arrays_complete'])} Complete, "
        f"{100 * rq1['n_arrays_complete'] / rq1['n_arrays']:.1f} %)")
    add(f"superpopulation basis: hifiasm-only, "
        f"{_int(rq1['n_superpop_haplotypes'])} assigned haplotypes / "
        f"{_int(rq1['n_superpop_individuals'])} individuals across "
        "AFR/AMR/EAS/EUR/SAS")
    add(f"                       "
        f"{_int(rq1['n_superpop_unassigned_haplotypes'])} hifiasm haplotypes / "
        f"{_int(rq1['n_superpop_unassigned_individuals'])} individual (HG005) "
        "unassigned, excluded")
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
    add("Per superpopulation (hifiasm-only; unassigned excluded from tests)")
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
        (f"hifiasm-only haploid total CNV by superpopulation "
         f"(N={rq1['n_superpop_haplotypes']} assigned)",
         "kw_haploid_superpop", "haploid_total_cnv"),
        (f"hifiasm-only diploid total CNV by superpopulation "
         f"(N={rq1['n_superpop_individuals']} assigned)",
         "kw_diploid_superpop", "diploid_total_cnv"),
        (f"hifiasm-only haploid Complete-only CNV by superpopulation "
         f"(N={rq1['n_superpop_haplotypes']} assigned)",
         "kw_haploid_complete_superpop", "haploid_complete_cnv"),
        ("Complete-array CNV by chromosome", "kw_complete_chr",
         "complete_array_cnv"),
        (f"all-assigned-array CNV by chromosome, Complete+Truncated "
         f"(sensitivity, N={rq1['n_assigned_arrays_all_status']})",
         "kw_all_assigned_chr", "array_cnv_all_assigned"),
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
        ("by superpopulation (hifiasm-only)", "qc_status_by_superpopulation"),
        ("by chromosome (assigned, hifiasm-only sensitivity)",
         "qc_status_by_chromosome_assigned_hifiasm_only"),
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
                       ("phasing", "by_phasing"),
                       ("superpopulation (hifiasm-only)", "by_superpop")):
        parts = []
        for group, counts in qc[key].items():
            total = sum(counts.values())
            rate = 100 * counts.get("Complete", 0) / total if total else 0.0
            parts.append(f"{group} {counts.get('Complete', 0)}/{total} "
                         f"({rate:.1f}%)")
        add(f"    {label:<16s} " + "; ".join(parts))
    hif = _row_for(rows_cnv, "qc_status_by_phasing_hifiasm_only",
                   "fisher_exact")
    if hif:
        add(f"    hifiasm-only trio vs hic Complete recovery: "
            f"Fisher p = {_p(hif.get('p_value'))} "
            f"(OR = {_num(hif.get('effect'), 3)})")
        parts = []
        for group, counts in qc["by_phasing_hifiasm"].items():
            total = sum(counts.values())
            rate = 100 * counts.get("Complete", 0) / total if total else 0.0
            parts.append(f"{group} {counts.get('Complete', 0)}/{total} "
                         f"({rate:.1f}%)")
        add(f"    {'hifiasm phasing':<16s} " + "; ".join(parts))
    add("")
    add("Within-individual homologue CNV (paired hap1/hap2 per individual)")
    hom = rq1["homologs"]
    for key, label in (("all", "all individuals"),
                       ("hifiasm", "hifiasm only")):
        sp = hom["spearman"][key]
        add(f"  Spearman rho, {label:<15s} N = {_int(sp['n'])}: "
            f"rho = {_num(sp['rho'], 3)}  p = {_p(sp['p'])}")
    for key, label in (("trio", "trio: pat(hap1) vs mat(hap2)"),
                       ("hic", "hic:  hap1 vs hap2")):
        wx = hom["wilcoxon"][key]
        add(f"  Wilcoxon signed-rank, {label:<30s} N = {_int(wx['n'])}: "
            f"p = {_p(wx['p'])}  rank-biserial = "
            f"{_num(wx['rank_biserial'], 3)}")
    add("")
    add("Biological sex (diploid total CNV, Mann-Whitney U)")
    sex = rq1["sex_mwu"]
    female = _desc(rows_cnv, "cnv_by_sex", "diploid_total_cnv", "female")
    male = _desc(rows_cnv, "cnv_by_sex", "diploid_total_cnv", "male")
    add(f"  female n = {_int(female.get('n_a'))} mean = "
        f"{_num(female.get('mean_a'))} median = {_num(female.get('median_a'))};"
        f" male n = {_int(male.get('n_a'))} mean = {_num(male.get('mean_a'))} "
        f"median = {_num(male.get('median_a'))}")
    add(f"  Mann-Whitney U = {_num(sex.get('U'), 1)}  "
        f"p = {_p(sex.get('p'))}  Cliff d = {_num(sex.get('cliffs_delta'), 3)}")
    add("")
    add("Sensitivity: all chromosome-assigned arrays (Complete + Truncated)")
    add(f"  Kruskal-Wallis across chr13/14/15/21/22, "
        f"N = {_int(rq1['n_assigned_arrays_all_status'])} arrays: "
        f"H = {_num(rq1['kw_all_assigned_chr'].get('H'), 2)}  "
        f"p = {_p(rq1['kw_all_assigned_chr'].get('p'))}  "
        f"epsilon^2 = {_num(rq1['kw_all_assigned_chr'].get('epsilon_sq'), 3)}")
    add("  (no Complete flank filter; confirms the per-chromosome array-size "
        "conclusion)")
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
    add("Length-shift rate by superpopulation "
        "(hifiasm-only, reliable units; unassigned excluded)")
    add("  superpop      units  shifted  rate%")
    for pop, counts in rq2["by_superpop"].items():
        total = counts["Length shift"] + counts["Canonical"]
        rate = 100 * counts["Length shift"] / total if total else 0.0
        add(f"  {pop:<10s}{total:>8,}{counts['Length shift']:>9,}{rate:>8.1f}")
    add("  (unit-level chi-square intentionally omitted: units are "
        "pseudoreplicated")
    add("   within haplotypes/individuals; use the per-entity rate tests below.)")
    add("")
    add("Tests (chi-square unless stated; Fisher exact added for 2x2 tables)")
    for label, analysis, test in (
        ("shift rate by chromosome (incl. unassigned)", "shift_by_chromosome",
         "chi_square"),
        ("shift rate by chromosome (assigned only)",
         "shift_by_chromosome_assigned", "chi_square"),
        ("shift rate by chromosome (assigned, hifiasm-only sensitivity)",
         "shift_by_chromosome_assigned_hifiasm_only", "chi_square"),
        ("shift rate by assembly_method", "shift_by_assembly_method",
         "chi_square"),
        ("shift rate by phasing", "shift_by_phasing", "chi_square"),
        ("shift rate by phasing (hifiasm-only sensitivity)",
         "shift_by_phasing_hifiasm_only", "chi_square"),
        ("inverted arrays vs Complete/Truncated", "inversion_by_status",
         "fisher_exact"),
        ("inverted arrays by chromosome", "inversion_by_chromosome",
         "chi_square"),
        ("first vs interior unit shift (Fisher)",
         "shift_first_vs_interior_unit", "fisher_exact"),
        ("|dev| first vs interior (Mann-Whitney U)",
         "deviation_first_vs_interior_unit", "mann_whitney_u"),
        ("45S vs IGS variance (Levene)", "core_igs_variance", "levene"),
        ("45S vs IGS distribution (Mann-Whitney U)",
         "core_igs_variance", "mann_whitney_u"),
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
    add("Superpopulation shift-rate tests on independent entities "
        "(n_shifted / n_reliable)")
    for key, label in (
        ("individual", "per individual, all reliable units"),
        ("haplotype", "per haplotype, all reliable units"),
        ("individual_complete_only", "per individual, Complete arrays only"),
        ("haplotype_complete_only", "per haplotype, Complete arrays only"),
    ):
        info = rq2["rate_tests"][key]
        analysis = {
            "individual": "shift_rate_superpopulation_per_individual",
            "haplotype": "shift_rate_superpopulation_per_haplotype",
            "individual_complete_only":
                "shift_rate_superpopulation_per_individual_complete_only",
            "haplotype_complete_only":
                "shift_rate_superpopulation_per_haplotype_complete_only",
        }[key]
        n_sig = sum(
            1 for row in rows_sv
            if row.get("analysis") == analysis
            and row.get("test") == "mann_whitney_u"
            and row.get("significant_bh") == "yes")
        add(f"  {label} (assigned entities = {_int(info['n_entities'])} "
            f"of {_int(info['n_entities_total'])} with data)")
        add(f"    Kruskal-Wallis p = {_p(info.get('p'))}  "
            f"epsilon^2 = {_num(info.get('epsilon_sq'), 3)}  "
            f"BH-significant pairs = {n_sig}/10")
        for pop in SUPERPOPS:
            values = info["groups"][pop]
            if not values:
                continue
            shifted, total = info["totals"][pop]
            add(f"    {pop:<4s} n = {len(values):<4d} "
                f"median rate = {100 * float(np.median(values)):5.1f}%  "
                f"mean = {100 * float(np.mean(values)):5.1f}%  "
                f"pooled = {shifted}/{total}")
    add("")
    add("Array-position check (three separate groups; arrays with >= 2 units)")
    for label in ("first_unit", "interior_unit", "last_unit"):
        counts = boundary["counts"][label]
        total = counts["Length shift"] + counts["Canonical"]
        rate = 100 * counts["Length shift"] / total if total else 0.0
        add(f"  {label:<15s} n = {total:>7,}  shifted = "
            f"{counts['Length shift']:>7,} ({rate:5.1f}%)  "
            f"len_method = {boundary['methods'][label]}")
    add("  first_unit and interior_unit BOTH use next_start -> comparable;")
    add("  last_unit uses end - start (the final RDNA interval is stretched "
        "through the IGS).")
    add("  -> The inflated last-unit rate is a length-estimator artifact, so "
        "first and last")
    add("     units are NOT pooled as a single 'boundary' group. The valid "
        "edge test is")
    add(f"     first_unit vs interior_unit: Fisher OR = "
        f"{_num(boundary['fisher'].get('odds_ratio'), 3)}  "
        f"p = {_p(boundary['fisher'].get('p'))};")
    add(f"     Mann-Whitney U on |dev|: Cliff d = "
        f"{_num(boundary['deviation_mwu'].get('cliffs_delta'), 3)}  "
        f"p = {_p(boundary['deviation_mwu'].get('p'))}")
    add("")
    add("45S core vs IGS variance decomposition "
        "(IGS = unit_len - anchor_len)")
    core = rq2["core_igs"]
    for label, key in (("45S core", "anchor"), ("IGS", "igs")):
        d = core[key]
        add(f"  {label:<9s} n = {int(d['n']):>7,}  median = "
            f"{_num(d['median'], 0):>8s}  IQR = {_num(d['q1'], 0)}-"
            f"{_num(d['q3'], 0)}  mean = {_num(d['mean'], 1)}  "
            f"SD = {_num(d['sd'], 1)}")
    lev = core.get("levene", {})
    add(f"  Levene variance test: W = {_num(lev.get('statistic'), 2)}  "
        f"p = {_p(lev.get('p'))}  "
        f"variance ratio IGS/45S = {_num(lev.get('variance_ratio'), 1)}")
    add(f"  Mann-Whitney U on component lengths: "
        f"p = {_p(core['mwu'].get('p'))}  Cliff d = "
        f"{_num(core['mwu'].get('cliffs_delta'), 3)}")
    add(f"  excluded: {_int(core['n_unreliable'])} unreliable units, "
        f"{_int(core['n_negative_igs'])} with negative IGS")
    add("")
    add("Caveats")
    add("  * only 568/13,523 arrays (4.2 %) pass both flank checks, so Complete-only")
    add("    copy numbers are a lower bound rather than a cohort estimate;")
    add("  * 11,375 arrays cannot be named to a chromosome (shared p-arm/centromere)")
    add("    and are kept as acrocentric_unassigned in every total;")
    add("  * inversions (66 units in 11 arrays) are too sparse for per-chromosome")
    add("    inference - chi-square cells fall below 5 expected counts;")
    add("  * every superpopulation-stratified test is hifiasm-only: 4/5 verkko")
    add("    individuals (8/10 haplotypes) are EUR and verkko has almost no")
    add("    unplaced contigs, so pooling would bias EUR unit counts.  verkko")
    add("    remains in cohort totals, assembler comparisons and chromosome/")
    add("    intra-array analyses.  HG005 (2 hifiasm haplotypes, 1 individual)")
    add("    is unassigned and excluded from the five-population tests;")
    add("  * chromosome/QC chi-square rows are unit- or array-level and therefore")
    add("    descriptive (units/arrays within a haplotype are not independent);")
    add("    superpopulation shift inference uses one rate per individual or")
    add("    haplotype, never pseudoreplicated unit counts;")
    add("  * the 45S core and IGS are two components of the SAME unit, so the")
    add("    Levene/Mann-Whitney p-values in that decomposition are descriptive")
    add("    (the independence assumption is violated);")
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
    scope_note = superpop_scope_note(452, 450, "haplotype")
    check("superpop note total/assigned/unassigned",
          all(token in scope_note for token in
              ("n_total=452", "n_assigned=450", "n_unassigned=2")), True)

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

    check("position first", array_position(
        {"array_n_units": "5", "unit_index": "0"}), "first_unit")
    check("position interior", array_position(
        {"array_n_units": "5", "unit_index": "2"}), "interior_unit")
    check("position last", array_position(
        {"array_n_units": "5", "unit_index": "4"}), "last_unit")
    check("position single", array_position(
        {"array_n_units": "1", "unit_index": "0"}), "single_unit")

    igs_units = [
        {"len_reliable": "True", "anchor_len": "13000", "unit_len": "44838"},
        {"len_reliable": "True", "anchor_len": "13000", "unit_len": "12000"},
        {"len_reliable": "False", "anchor_len": "13000", "unit_len": "44838"},
    ]
    anchor, igs, counts = core_igs_values(igs_units)
    check("core/IGS excludes negative IGS and unreliable",
          (anchor, igs, counts),
          ([13000.0], [31838.0], {"n_unreliable": 1, "n_negative_igs": 1}))
    core_table = StatTable()
    core = analyse_core_igs(
        [{"len_reliable": "True", "anchor_len": str(13000 + i),
          "unit_len": str(44000 + 100 * i)} for i in range(8)], core_table)
    check("core/IGS test rows",
          {row["test"] for row in core_table.rows},
          {"descriptive", "levene", "mann_whitney_u"})
    check("core/IGS Levene present", "levene" in core, True)

    fish_table = StatTable()
    fish = fisher_pair(
        fish_table, rq="RQ2", analysis="f", trait="length_shifted",
        group_by="unit_position",
        counts={"first_unit": {"Length shift": 10, "Canonical": 90},
                "interior_unit": {"Length shift": 40, "Canonical": 60}},
        labels=("Length shift", "Canonical"), event="Length shift",
        order=("first_unit", "interior_unit"))
    check("Fisher pair test row", fish_table.rows[0]["test"], "fisher_exact")
    check("Fisher pair OR", round(fish["odds_ratio"], 3), 0.167)
    check("Fisher pair p < 0.001", fish["p"] < 1e-3, True)

    mwu_table = StatTable()
    mwu = mannwhitney_pair(
        mwu_table, rq="RQ1", analysis="m", trait="x", group_by="sex",
        a_label="female", b_label="male",
        a_values=[1, 2, 3], b_values=[4, 5, 6])
    check("Mann-Whitney pair Cliff delta", mwu["cliffs_delta"], -1.0)
    check("Mann-Whitney pair row n",
          (mwu_table.rows[0]["n_a"], mwu_table.rows[0]["n_b"]), ("3", "3"))

    rate_units = [
        {"sample_id": "S1", "tag": "S1_hap1", "superpopulation": "EUR",
         "len_reliable": "True", "length_shifted": "True"},
        {"sample_id": "S1", "tag": "S1_hap1", "superpopulation": "EUR",
         "len_reliable": "True", "length_shifted": "False"},
        {"sample_id": "S1", "tag": "S1_hap2", "superpopulation": "EUR",
         "len_reliable": "True", "length_shifted": "False"},
        {"sample_id": "S2", "tag": "S2_hap1", "superpopulation": "AFR",
         "len_reliable": "True", "length_shifted": "True"},
    ]
    counts, meta = entity_shift_counts(rate_units, lambda u: u["sample_id"])
    check("per-entity shift counts",
          (counts["S1"], counts["S2"], meta["S1"]["superpopulation"]),
          ([1, 3], [1, 1], "EUR"))
    rate_table = StatTable()
    rate_res = add_rate_analysis(
        rate_table, rq="RQ2", analysis="r", trait="rate",
        counts=counts, meta=meta, order=SUPERPOPS,
        entity_label="individual")
    check("rate analysis has descriptives + omnibus",
          [row["test"] for row in rate_table.rows],
          ["descriptive", "descriptive", "kruskal_wallis"])
    check("rate analysis groups",
          (rate_res["groups"]["EUR"], rate_res["groups"]["AFR"]),
          ([1 / 3], [1.0]))
    check("rate analysis assigned entity counts",
          (rate_res["n_entities_total"], rate_res["n_entities_assigned"]),
          (2, 2))

    hom_rows = []
    for i, (n1, n2, phasing, method) in enumerate((
            (10, 12, "trio", "hifiasm"),
            (20, 18, "trio", "hifiasm"),
            (30, 33, "hic", "verkko"))):
        hom_rows.append({
            "sample_id": f"S{i + 1}", "hap": "hap1", "n_units": str(n1),
            "n_units_complete": "0", "n_arrays": "1",
            "n_arrays_complete": "0", "superpopulation": "EUR",
            "population_abbreviation": "GBR", "phasing": phasing,
            "assembly_method": method,
        })
        hom_rows.append({
            "sample_id": f"S{i + 1}", "hap": "hap2", "n_units": str(n2),
            "n_units_complete": "0", "n_arrays": "1",
            "n_arrays_complete": "0", "superpopulation": "EUR",
            "population_abbreviation": "GBR", "phasing": phasing,
            "assembly_method": method,
        })
    pairs = paired_haplotypes(hom_rows)
    check("paired haplotypes", len(pairs), 3)
    hom_table = StatTable()
    hom = analyse_homologs(hom_rows, hom_table)
    check("homolog cohort sizes",
          (hom["n_pairs"], hom["n_pairs_hifiasm"],
           hom["n_trio"], hom["n_hic"]), (3, 2, 2, 1))
    check("homolog test rows",
          {row["test"] for row in hom_table.rows},
          {"spearman", "wilcoxon_signed_rank"})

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
