#!/usr/bin/env python3
"""Stage 4B: publication-grade figures for the 45S rDNA characterisation.

Pipeline position
-----------------
Consumes exactly the tables written by Stage 3 (``src/qc_and_assign.py``) and
Stage 4A (``src/stats_profile.py``) and re-derives nothing that Stage 3 already
decided:

``results/tables/units_master.tsv``  unit classes (``strand``, ``length_shifted``)
``results/tables/array_qc.tsv``      ``Complete``/``Truncated`` + chromosome call
``results/tables/cnv_summary.tsv``   copy number at the Stage 3 scopes
``results/tables/stats_cnv.tsv``     RQ1 p-values annotated onto the figures
``results/tables/stats_sv.tsv``      RQ2 p-values annotated onto the figures

p-values are **read from the Stage 4A tables** (never recomputed here), so a
figure caption and ``stats_cnv.tsv`` can never disagree.

Outputs (300 dpi PNG + vector PDF) in ``results/figures/``
---------------------------------------------------------
``figA_assembly_qc``        stacked Complete/Truncated proportions per
                            acrocentric chromosome (+ unassigned) and Complete
                            recovery by ``assembly_method`` and ``phasing``
                            (+ hifiasm-only trio/hic Fisher annotation)
``figB_cnv_distributions``  hifiasm-only haploid/diploid superpopulation
                            violins (N = 450 assigned haplotypes / 225
                            individuals; HG005's 2 unassigned haplotypes noted)
                            and all-assembler Complete-array copy number by
                            chromosome, with inner boxplots and Kruskal-Wallis p
``figC_intra_array_waterfall``  intra-array unit-class waterfall for all 568
                            Complete arrays + unit-length distribution around
                            the 44,838 bp ``KY962518-ROT`` reference (+ the
                            first-vs-interior ``next_start`` control test)
``dotplots/``               ``andro -p ref`` self-vs-reference dotplots for
                            2-3 hand-picked Complete arrays (tiny slices)

Usage
-----
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python3 -m src.plot_figures                 # A, B, C + dotplots
    python3 -m src.plot_figures --skip-dotplots # figures only
    python3 -m src.plot_figures --only-dotplots # dotplots only
    python3 -m src.plot_figures --self-test     # logic self-test, no data
"""

from __future__ import annotations

import argparse
import csv
import math
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # headless: no X11 on compute nodes

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy import stats  # noqa: E402

if __package__ in (None, ""):  # allow `python3 src/plot_figures.py`
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from src import config  # type: ignore[no-redef]
    from src.stats_profile import (  # type: ignore[no-redef]
        ACRO, ARRAY_TABLE, CANON, CNV_TABLE, SHIFT_MAX, SHIFT_MIN,
        STATS_CNV_TABLE, STATS_SV_TABLE, SUPERPOPS, UNITS_TABLE,
        complete_array_units, diploid_totals, read_tsv, unit_class,
        units_with_context, wilson_ci,
    )
else:
    from . import config
    from .stats_profile import (
        ACRO, ARRAY_TABLE, CANON, CNV_TABLE, SHIFT_MAX, SHIFT_MIN,
        STATS_CNV_TABLE, STATS_SV_TABLE, SUPERPOPS, UNITS_TABLE,
        complete_array_units, diploid_totals, read_tsv, unit_class,
        units_with_context, wilson_ci,
    )

# --------------------------------------------------------------------------- #
# Outputs / style
# --------------------------------------------------------------------------- #
FIG_DIR = config.FIGURES_DIR
DOTPLOT_DIR = FIG_DIR / "dotplots"
DPI = 300
#: Maximum slice length handed to ``andro`` for a representative dotplot.
MAX_DOTPLOT_SPAN = 500_000

#: Unit classes, in plotting order (``Unreliable`` only exists in 11 units).
UNIT_CLASSES = ("Canonical", "Length shift", "Inversion", "Unreliable")
CLASS_COLORS = {
    "Canonical": "#3B6FB6",     # blue
    "Length shift": "#E08214",  # orange
    "Inversion": "#7B52AB",     # purple
    "Unreliable": "#CFCFCF",    # grey
}
STATUS_COLORS = {"Complete": "#3B6FB6", "Truncated": "#D9D9D9"}
SUPERPOP_COLORS = dict(zip(SUPERPOPS,
                           ("#4477AA", "#EE6677", "#228833", "#CCBB44", "#AA3377")))
CHR_COLORS = dict(zip(ACRO, ("#4477AA", "#66CCEE", "#228833", "#CCBB44", "#AA3377")))


def setup_style() -> None:
    """Publication defaults: small sans-serif text, thin spines, editable PDFs."""
    plt.rcParams.update({
        "figure.dpi": 150,
        "savefig.dpi": DPI,
        "savefig.bbox": "tight",
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 8,
        "axes.titlesize": 9,
        "axes.labelsize": 8,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "legend.frameon": False,
        "pdf.fonttype": 42,   # TrueType -> editable text in Illustrator/Inkscape
        "ps.fonttype": 42,
    })


def save(fig: plt.Figure, stem: str, out_dir: Path = FIG_DIR) -> list[Path]:
    """Write ``<stem>.png`` (300 dpi) and ``<stem>.pdf``; return both paths."""
    out_dir.mkdir(parents=True, exist_ok=True)
    written = []
    for suffix in ("png", "pdf"):
        path = out_dir / f"{stem}.{suffix}"
        fig.savefig(path, dpi=DPI)
        written.append(path)
    plt.close(fig)
    return written


# --------------------------------------------------------------------------- #
# Small shared helpers
# --------------------------------------------------------------------------- #
def p_label(p: float) -> str:
    """Compact p-value label for a figure annotation."""
    try:
        value = float(p)
    except (TypeError, ValueError):
        return "p = n/a"
    if not math.isfinite(value):
        return "p = n/a"
    if value <= 0.0:
        return "p < 1e-300"
    if value < 1e-3:
        return f"p = {value:.1e}"
    return f"p = {value:.3f}"


def lookup_stat(rows: list[dict[str, str]], analysis: str, test: str,
                trait: str = "") -> dict[str, str]:
    """Return the first stats row matching ``analysis``/``test``/``trait``."""
    for row in rows:
        if row.get("analysis") == analysis and row.get("test") == test:
            if not trait or row.get("trait") == trait:
                return row
    return {}


def stat_p(rows: list[dict[str, str]], analysis: str, test: str,
           trait: str = "") -> float:
    """p-value of a stats row, or ``nan`` when the row is absent."""
    row = lookup_stat(rows, analysis, test, trait)
    try:
        return float(row.get("p_value", "nan"))
    except (TypeError, ValueError):
        return math.nan


#: Every ``(analysis, test, trait)`` key consumed by a figure annotation.
#: ``trait == ""`` means "first row with that analysis/test".  Kept in one
#: place so ``--self-test`` and ``main`` can prove that ``stats_cnv.tsv`` /
#: ``stats_sv.tsv`` satisfy every lookup (zero missing-key warnings).
STAT_KEYS: tuple[tuple[str, str, str], ...] = (
    ("qc_status_by_chromosome_assigned", "chi_square", ""),
    ("qc_status_by_assembly_method", "chi_square", ""),
    ("qc_status_by_phasing", "chi_square", ""),
    ("qc_status_by_phasing_hifiasm_only", "fisher_exact", ""),
    ("cnv_superpopulation", "kruskal_wallis", "haploid_total_cnv"),
    ("cnv_superpopulation", "kruskal_wallis", "diploid_total_cnv"),
    ("cnv_chromosome_complete_only", "kruskal_wallis", "complete_array_cnv"),
    ("cnv_chromosome_all_assigned_sensitivity", "kruskal_wallis",
     "array_cnv_all_assigned"),
    ("shift_by_chromosome_assigned", "chi_square", ""),
    ("shift_first_vs_interior_unit", "fisher_exact", ""),
)


def missing_stat_keys(stats_cnv: list[dict[str, str]],
                     stats_sv: list[dict[str, str]]) -> list[str]:
    """Return the figure lookup keys absent from the two Stage 4A tables."""
    missing: list[str] = []
    for analysis, test, trait in STAT_KEYS:
        rows = stats_sv if analysis.startswith("shift_") else stats_cnv
        if not lookup_stat(rows, analysis, test, trait):
            missing.append(f"{analysis}/{test}/{trait or '*'}")
    return missing


def violin_with_box(ax: plt.Axes, groups: list[list[float]], labels: list[str],
                    colors: list[str], *, width: float = 0.72,
                    box_width: float = 0.14) -> None:
    """Draw violins (no extrema) with a white inner box and median line.

    Matplotlib-only on purpose: the cohort is 462 haplotypes / 231 individuals /
    568 arrays, so KDE bandwidth is stable without seaborn (which the repo does
    not use anywhere else).  ``n`` is appended to each tick label.
    """
    usable = [(i, values) for i, values in enumerate(groups) if values]
    if not usable:
        return
    positions = [i + 1 for i, _ in usable]
    data = [values for _, values in usable]
    parts = ax.violinplot(data, positions=positions, widths=width,
                          showextrema=False, showmedians=False)
    for body, (i, _) in zip(parts["bodies"], usable):
        body.set_facecolor(colors[i])
        body.set_edgecolor("black")
        body.set_linewidth(0.5)
        body.set_alpha(0.75)
        body.set_zorder(2)
    for position, values, (i, _) in zip(positions, data, usable):
        q1, median, q3 = np.percentile(values, [25, 50, 75])
        iqr = q3 - q1
        low = max(min(values), q1 - 1.5 * iqr)
        high = min(max(values), q3 + 1.5 * iqr)
        ax.plot([position, position], [low, high], color="black", lw=0.6,
                zorder=3)
        ax.add_patch(plt.Rectangle((position - box_width / 2, q1), box_width,
                                   max(q3 - q1, 0.01), facecolor="white",
                                   edgecolor="black", linewidth=0.6, zorder=4))
        ax.plot([position - box_width / 2, position + box_width / 2],
                [median, median], color="black", lw=1.0, zorder=5)
    ax.set_xticks(positions)
    # sample size lives in the tick label: never collides with the panel title
    ax.set_xticklabels([f"{labels[i]}\n(n={len(values):,})"
                        for (i, values) in usable])
    ax.set_xlim(0.4, len(groups) + 0.6)
    ax.margins(y=0.06)


def kruskal_p(groups: list[list[float]]) -> float:
    """Kruskal-Wallis p for the figure subtitle (descriptive annotation only)."""
    usable = [values for values in groups if len(values) > 1]
    if len(usable) < 2:
        return math.nan
    try:
        return float(stats.kruskal(*usable).pvalue)
    except ValueError:
        return math.nan


def fig_bracket(ax: plt.Axes, x1: float, x2: float, y: float, text: str,
                height: float) -> None:
    """Draw a significance bracket with ``text`` above it."""
    ax.plot([x1, x1, x2, x2], [y, y + height, y + height, y], lw=0.7,
            color="black", clip_on=False)
    ax.text((x1 + x2) / 2, y + height, text, ha="center", va="bottom",
            fontsize=6.5, clip_on=False)


def _num(value: object, digits: int = 1) -> str:
    """Format a number for a figure annotation (``n/a`` when missing)."""
    try:
        number = float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return "n/a"
    if not math.isfinite(number):
        return "n/a"
    return f"{number:.{digits}f}"


# --------------------------------------------------------------------------- #
# Figure A -- assembly QC
# --------------------------------------------------------------------------- #
def fig_a_status_by_chromosome(arrays: list[dict[str, str]]) -> dict[str, dict[str, int]]:
    """``{group: {"Complete": n, "Truncated": n}}`` for the QC groups of Figure A."""
    groups = ACRO + (config.UNASSIGNED_LABEL,)
    counts = {group: {"Complete": 0, "Truncated": 0} for group in groups}
    for row in arrays:
        if row["chr"] in counts:
            counts[row["chr"]][row["status"]] += 1
    return counts


def fig_a_recovery_rates(arrays: list[dict[str, str]]) -> dict[str, dict[str, int]]:
    """Complete/Truncated counts per ``assembly_method`` and per ``phasing``."""
    out: dict[str, dict[str, int]] = {}
    for factor in ("assembly_method", "phasing"):
        for row in arrays:
            key = f"{factor}:{row[factor]}"
            bucket = out.setdefault(key, {"Complete": 0, "Truncated": 0})
            bucket[row["status"]] += 1
    return out


def figure_a(arrays: list[dict[str, str]], stats_cnv: list[dict[str, str]],
             out_dir: Path = FIG_DIR) -> list[Path]:
    """Two-panel assembly QC figure (Slide 6, left)."""
    by_chr = fig_a_status_by_chromosome(arrays)
    by_rate = fig_a_recovery_rates(arrays)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.0, 4.0),
                                   gridspec_kw={"width_ratios": [1.55, 1.0]},
                                   layout="constrained")

    # ---- panel 1: stacked proportions per chromosome -----------------------
    groups = list(by_chr)
    complete = np.array([by_chr[g]["Complete"] for g in groups], dtype=float)
    truncated = np.array([by_chr[g]["Truncated"] for g in groups], dtype=float)
    total = complete + truncated
    frac = np.divide(complete, total, out=np.zeros_like(complete), where=total > 0)
    x = np.arange(len(groups))
    ax1.bar(x, frac, width=0.66, color=STATUS_COLORS["Complete"],
            edgecolor="black", linewidth=0.5, label="Complete", zorder=2)
    ax1.bar(x, 1.0 - frac, bottom=frac, width=0.66,
            color=STATUS_COLORS["Truncated"], edgecolor="black", linewidth=0.5,
            label="Truncated", zorder=2)
    for i, group in enumerate(groups):
        n_total = int(total[i])
        share = 100 * by_chr[group]["Complete"] / n_total if n_total else 0.0
        ax1.annotate(f"{by_chr[group]['Complete']:,}/{n_total:,}", (i, 1.02),
                     ha="center", va="bottom", fontsize=6.8)
        if frac[i] > 0.12:
            ax1.annotate(f"{share:.1f} %", (i, frac[i] / 2), ha="center",
                         va="center", fontsize=6.5, color="white")
        else:
            ax1.annotate(f"{share:.1f} %", (i, frac[i] + 0.045), ha="center",
                         va="bottom", fontsize=6.5, color="black")
    ax1.set_xticks(x)
    ax1.set_xticklabels([g.replace(config.UNASSIGNED_LABEL, "unassigned")
                         for g in groups], rotation=25, ha="right")
    ax1.set_ylabel("proportion of tandem arrays")
    ax1.set_ylim(0, 1.10)
    ax1.set_yticks(np.arange(0, 1.01, 0.25))
    chi = lookup_stat(stats_cnv, "qc_status_by_chromosome_assigned", "chi_square")
    ax1.set_title("a  Complete (blue) vs Truncated (grey) arrays per chromosome\n"
                  f"all assemblers; {p_label(chi.get('p_value', 'nan'))} between "
                  f"assigned chromosomes (chi-square, Cramer's V = "
                  f"{_num(chi.get('effect'), 2)})",
                  loc="left")

    # ---- panel 2: recovery by assembly_method / phasing -------------------
    order = [key for key in ("assembly_method:hifiasm", "assembly_method:verkko",
                             "phasing:trio", "phasing:hic") if key in by_rate]
    labels = [key.split(":", 1)[1] for key in order]
    colors = [CLASS_COLORS["Canonical"] if key.startswith("assembly_method")
              else CLASS_COLORS["Length shift"] for key in order]
    values, lows, highs, ns = [], [], [], []
    for key in order:
        counts = by_rate[key]
        n = counts["Complete"] + counts["Truncated"]
        rate = 100 * counts["Complete"] / n if n else 0.0
        lo, hi = wilson_ci(counts["Complete"], n)
        values.append(rate)
        lows.append(rate - 100 * lo)
        highs.append(100 * hi - rate)
        ns.append((counts["Complete"], n))
    positions = np.arange(len(order))
    ax2.bar(positions, values, width=0.6, color=colors, edgecolor="black",
            linewidth=0.5, zorder=2)
    ax2.errorbar(positions, values, yerr=[lows, highs], fmt="none",
                 ecolor="black", elinewidth=0.7, capsize=2.5, zorder=3)
    for i, (value, (k, n)) in enumerate(zip(values, ns)):
        ax2.annotate(f"{k:,}/{n:,}", (i, value + highs[i]), ha="center",
                     va="bottom", fontsize=6.5, xytext=(0, 2),
                     textcoords="offset points")
    ax2.set_xticks(positions)
    ax2.set_xticklabels(labels)
    ax2.set_ylabel("Complete arrays (%)")
    top = max([v + h for v, h in zip(values, highs)] or [1.0])
    ax2.set_ylim(0, top * 1.32)
    ax2.legend(handles=[Patch(facecolor=CLASS_COLORS["Canonical"],
                              label="Assembly method"),
                        Patch(facecolor=CLASS_COLORS["Length shift"],
                              label="Phasing")],
               title="Factor", loc="upper right")
    method_p = stat_p(stats_cnv, "qc_status_by_assembly_method", "chi_square")
    phasing_p = stat_p(stats_cnv, "qc_status_by_phasing", "chi_square")
    hifiasm_phasing_p = stat_p(stats_cnv,
                               "qc_status_by_phasing_hifiasm_only",
                               "fisher_exact")
    ax2.set_title("b  Complete-array recovery by assembly method and phasing\n"
                  f"all arrays (verkko retained): method {p_label(method_p)}; "
                  f"phasing {p_label(phasing_p)} (chi-square, Wilson 95 % CI)\n"
                  f"hifiasm-only trio vs hic: Fisher {p_label(hifiasm_phasing_p)}",
                  loc="left")
    return save(fig, "figA_assembly_qc", out_dir)


# --------------------------------------------------------------------------- #
# Figure B -- copy-number distributions
# --------------------------------------------------------------------------- #
def superpop_values(rows: list[dict[str, object]], column: str) -> list[list[float]]:
    """Per-superpopulation values (AFR..SAS order; unassigned dropped)."""
    return [[float(row[column]) for row in rows
             if row.get("superpopulation") == pop] for pop in SUPERPOPS]


def figure_b(arrays: list[dict[str, str]], cnv: list[dict[str, str]],
             stats_cnv: list[dict[str, str]],
             out_dir: Path = FIG_DIR) -> list[Path]:
    """Multi-panel violins: haploid, diploid and Complete-only copy number."""
    haplo = [row for row in cnv if row["scope"] == "haplotype"]
    # Superpopulation panels are hifiasm-only.  The 10 verkko haplotypes stay
    # in panel c (chromosome-level) and in the cohort totals, but 8/10 are EUR
    # with almost no unplaced contigs, so pooling them would bias EUR CNV.
    haplo_hif = [row for row in haplo if row["assembly_method"] == "hifiasm"]
    diplo_hif = diploid_totals(haplo_hif)
    complete = [row for row in arrays
                if row["status"] == "Complete" and row["chr"] in ACRO]
    fig, axes = plt.subplots(1, 3, figsize=(11.0, 3.9), layout="constrained")

    panels = (
        (axes[0], superpop_values(haplo_hif, "n_units"), list(SUPERPOPS),
         [SUPERPOP_COLORS[p] for p in SUPERPOPS], "rDNA copy number per haplotype",
         "a  Haploid total copy number (hifiasm-only)",
         "cnv_superpopulation", "haploid_total_cnv",
         len(haplo_hif), "haplotypes"),
        (axes[1], superpop_values(diplo_hif, "n_units"), list(SUPERPOPS),
         [SUPERPOP_COLORS[p] for p in SUPERPOPS],
         "rDNA copy number per diploid individual",
         "b  Diploid total copy number (hifiasm-only)",
         "cnv_superpopulation", "diploid_total_cnv",
         len(diplo_hif), "individuals"),
        (axes[2], [[float(row["n_units"]) for row in complete if row["chr"] == chrom]
                   for chrom in ACRO], list(ACRO),
         [CHR_COLORS[c] for c in ACRO], "copy number of Complete arrays",
         "c  Complete-array copy number (all assemblers)",
         "cnv_chromosome_complete_only", "complete_array_cnv", None, ""),
    )
    for (ax, groups, labels, colors, ylabel, title, analysis, trait,
         n_total_entities, entity) in panels:
        violin_with_box(ax, groups, labels, colors)
        ax.set_ylabel(ylabel)
        p_value = stat_p(stats_cnv, analysis, "kruskal_wallis", trait)
        if not math.isfinite(p_value):
            p_value = kruskal_p(groups)
        total_n = sum(len(values) for values in groups)
        if analysis == "cnv_superpopulation":
            n_unassigned = n_total_entities - total_n
            # Short lines: long single-line titles overlap neighbouring panels.
            scope = (f"N = {total_n:,} assigned {entity}; "
                     f"{n_total_entities:,} total, {n_unassigned:,} unassigned")
            test_line = (f"Kruskal-Wallis {p_label(p_value)}; "
                         "AFR/AMR/EAS/EUR/SAS")
            extra = ""
        else:
            scope = f"N = {total_n:,} Complete arrays"
            test_line = f"Kruskal-Wallis {p_label(p_value)}"
            s_row = lookup_stat(stats_cnv,
                                "cnv_chromosome_all_assigned_sensitivity",
                                "kruskal_wallis", "array_cnv_all_assigned")
            s_p = stat_p(stats_cnv,
                         "cnv_chromosome_all_assigned_sensitivity",
                         "kruskal_wallis", "array_cnv_all_assigned")
            extra = (f"\nall-assigned sensitivity {p_label(s_p)} "
                     f"(N = {_num(s_row.get('n_a'), 0)})")
        ax.set_title(f"{title}\n{scope}\n{test_line}{extra}", loc="left")
    return save(fig, "figB_cnv_distributions", out_dir)


# --------------------------------------------------------------------------- #
# Figure C -- intra-array structural heterogeneity
# --------------------------------------------------------------------------- #
def unit_class_matrix(pairs: list[tuple[dict[str, str], list[dict[str, str]]]]
                      ) -> tuple[np.ndarray, np.ndarray, int]:
    """Class-code matrix (``-1`` = no unit) plus array spans, shortest first.

    ``pairs`` comes from :func:`stats_profile.complete_array_units`, which is
    already sorted by unit count, so row 0 is the shortest Complete array and the
    heatmap forms the staircase of the "waterfall".
    """
    n_arrays = len(pairs)
    max_units = max((len(members) for _, members in pairs), default=0)
    codes = np.full((n_arrays, max_units), -1, dtype=int)
    spans = np.zeros(n_arrays, dtype=float)
    for row, (array, members) in enumerate(pairs):
        spans[row] = float(array["array_span"])
        for column, unit in enumerate(members):
            codes[row, column] = UNIT_CLASSES.index(unit_class(unit))
    return codes, spans, max_units


def figure_c(units: list[dict[str, str]], arrays: list[dict[str, str]],
             stats_sv: list[dict[str, str]],
             out_dir: Path = FIG_DIR) -> list[Path]:
    """Waterfall of unit classes across Complete arrays + unit-length density."""
    pairs = complete_array_units(units, arrays)
    codes, spans, max_units = unit_class_matrix(pairs)
    masked = np.ma.masked_less(codes, 0)
    cmap = ListedColormap([CLASS_COLORS[name] for name in UNIT_CLASSES])
    norm = BoundaryNorm(np.arange(-0.5, len(UNIT_CLASSES) + 0.5, 1.0),
                        cmap.N)

    fig, (ax1, ax2, ax3) = plt.subplots(
        1, 3, figsize=(12.0, 4.6), layout="constrained",
        gridspec_kw={"width_ratios": [3.1, 0.75, 1.5]})
    # ---- panel 1: waterfall ------------------------------------------------
    ax1.imshow(masked, aspect="auto", origin="lower", cmap=cmap, norm=norm,
               interpolation="nearest")
    ax1.set_xlabel("repeat unit index within the array")
    ax1.set_ylabel(f"Complete arrays (n = {len(pairs):,}), shortest \u2192 longest")
    ax1.set_xlim(-0.5, max_units - 0.5)
    ax1.set_ylim(-0.5, len(pairs) - 0.5)
    ax1.set_xticks(np.arange(0, max_units, max(1, max_units // 12)))
    ax1.spines["right"].set_visible(True)
    ax1.legend(handles=[Patch(facecolor=CLASS_COLORS[name], label=name)
                        for name in UNIT_CLASSES],
               loc="upper left", bbox_to_anchor=(1.01, 1.0), ncol=1)
    n_units_complete = int(sum(len(members) for _, members in pairs))
    n_shift = int((codes == UNIT_CLASSES.index("Length shift")).sum())
    n_inv = int((codes == UNIT_CLASSES.index("Inversion")).sum())
    shift_p = stat_p(stats_sv, "shift_by_chromosome_assigned", "chi_square")
    shift_hif_p = stat_p(
        stats_sv, "shift_by_chromosome_assigned_hifiasm_only", "chi_square")
    position_p = stat_p(stats_sv, "shift_first_vs_interior_unit",
                        "fisher_exact")
    ax1.set_title("a  Intra-array unit classes, Complete arrays (all assemblers)\n"
                  f"{n_units_complete:,} units: {n_shift:,} length-shifted "
                  f"({100 * n_shift / max(n_units_complete, 1):.1f} %), "
                  f"{n_inv:,} inverted\n"
                  f"assigned-chromosome shift: unit-level chi-square "
                  f"{p_label(shift_p)} (hifiasm-only {p_label(shift_hif_p)}); "
                  "units not independent\n"
                  f"first vs interior (both next_start): unit-level Fisher "
                  f"{p_label(position_p)}; last uses end-start (not pooled)",
                  loc="left")

    # ---- panel 2: array span strip (shares the waterfall rows) ------------
    ranks = np.arange(len(spans)) + 0.5
    ax2.barh(ranks, spans / 1000.0, height=1.0, color="#9E9E9E", linewidth=0)
    ax2.set_ylim(-0.5, len(pairs) - 0.5)
    ax2.set_xlabel("array span (kb)")
    ax2.set_yticks([])
    ax2.spines["left"].set_visible(False)

    # ---- panel 3: unit length distribution --------------------------------
    lengths = np.array([int(unit["unit_len"]) for unit in units
                        if unit["len_reliable"] == "True"], dtype=float)
    # 65 % of units sit within +/-1 kb of the reference, so a linear density over
    # the full 5-140 kb range would be one spike.  Counts per 250 bp bin on a log
    # axis keeps the peak *and* the IGS shoulders visible; the KDE is rescaled to
    # the same unit (expected units per bin).
    width = 250
    low, high = 30_000, 75_000
    bins = np.arange(low, high + width, width)
    ax3.hist(lengths, bins=bins, color="#B0B0B0", edgecolor="#666666",
             linewidth=0.3, zorder=2, label="observed")
    if lengths.size > 10:
        grid = np.linspace(low, high, 600)
        density = stats.gaussian_kde(lengths, bw_method=0.12)(grid)
        ax3.plot(grid, density * lengths.size * width,
                 color=CLASS_COLORS["Canonical"], lw=1.0, zorder=3,
                 label="Gaussian KDE")
        ax3.legend(loc="upper right")
    ax3.set_yscale("log")
    ax3.axvspan(SHIFT_MIN, SHIFT_MAX, color=CLASS_COLORS["Canonical"],
                alpha=0.10, zorder=1)
    ax3.axvline(CANON, color="black", lw=0.9, ls="--", zorder=4)
    ax3.annotate(f"KY962518-ROT\n{CANON:,} bp", (CANON, 1.6), xycoords="data",
                 ha="left", va="bottom", fontsize=6.3,
                 xytext=(3, 0), textcoords="offset points")
    ax3.axvline(SHIFT_MIN, color="#777777", lw=0.6, ls=":", zorder=3)
    ax3.axvline(SHIFT_MAX, color="#777777", lw=0.6, ls=":", zorder=3)
    canonical_share = 100 * (np.abs(lengths - CANON) <= 1000).mean()
    outside = int(((lengths < low) | (lengths > high)).sum())
    ax3.set_xlabel("repeat unit length (bp)")
    ax3.set_ylabel(f"units per {width} bp bin (log scale)")
    ax3.set_xlim(low, high)
    ax3.set_title(f"b  Unit length distribution (n = {lengths.size:,})\n"
                  f"{canonical_share:.1f} % within \u00b11 kb; median "
                  f"{np.median(lengths):,.0f} bp; {outside:,} units outside plot",
                  loc="left")
    ax3.ticklabel_format(axis="x", style="plain", useOffset=False)
    return save(fig, "figC_intra_array_waterfall", out_dir)


# --------------------------------------------------------------------------- #
# Representative ``andro -p ref`` dotplots
# --------------------------------------------------------------------------- #
def figure_slug(label: str, tag: str) -> str:
    """Filesystem-safe slug for a dotplot slice/log name."""
    keep = [ch if (ch.isalnum() or ch in "-_") else "_" for ch in f"{label}_{tag}"]
    return "".join(keep)


def pick_exemplars(units: list[dict[str, str]], arrays: list[dict[str, str]],
                   max_span: int = MAX_DOTPLOT_SPAN
                   ) -> dict[str, tuple[dict[str, str], list[dict[str, str]],
                                        int, dict[str, int]]]:
    """Choose one canonical, one length-shifted and one inverted Complete array.

    All three must be ``Complete`` (so the unit table is trustworthy) and fit in
    ``max_span`` bp (``andro`` dotplots cost O(span^2); 500 kb keeps them tiny).

    * ``canonical``    -- >= 3 units, every unit ``+`` and within +/-1 kb,
      smallest span (the "textbook" array);
    * ``length_shift`` -- maximal fraction of length-shifted units, then most
      shifted units, then smallest span (IGS length polymorphism);
    * ``inversion``    -- most ``-`` strand units, then smallest span (whole-array
      orientation flip).
    """
    scored = []
    for array, members in complete_array_units(units, arrays):
        kinds = defaultdict(int)
        for unit in members:
            kinds[unit_class(unit)] += 1
        scored.append((array, members, int(array["array_span"]), dict(kinds)))
    compact = [item for item in scored if item[2] <= max_span]

    picks: dict[str, tuple] = {}
    canonical = [item for item in compact
                 if item[0]["strand"] == "+" and len(item[1]) >= 3
                 and item[3].get("Canonical", 0) == len(item[1])]
    canonical.sort(key=lambda item: (item[2], item[0]["tag"]))
    if canonical:
        picks["canonical"] = canonical[0]

    shifted = [item for item in compact if item[3].get("Length shift", 0) >= 2]
    shifted.sort(key=lambda item: (-item[3]["Length shift"] / len(item[1]),
                                   -item[3]["Length shift"], item[2],
                                   item[0]["tag"]))
    if shifted:
        picks["length_shift"] = shifted[0]

    inverted = [item for item in compact if item[3].get("Inversion", 0) >= 1]
    inverted.sort(key=lambda item: (-item[3]["Inversion"], item[2], item[0]["tag"]))
    if inverted:
        picks["inversion"] = inverted[0]
    return picks


def assembly_paths() -> dict[str, str]:
    """``tag -> assembly FASTA``, reusing the Stage 1 manifest crawler."""
    if __package__ in (None, ""):
        from src.build_manifest import build_rows  # type: ignore[no-redef]
    else:
        from .build_manifest import build_rows
    rows, _problems = build_rows()
    return {f"{row['sample_id']}_{row['hap']}": row["path"] for row in rows
            if row["include_in_analysis"] == "True"}


def panel_members(array: dict[str, str], members: list[dict[str, str]]
                  ) -> list[dict[str, str]]:
    """Order array members to match ``andro``'s panel order for a slice.

    ``andro`` only reports rDNA in the forward orientation (see
    ``scripts/01_pilot_andro.pbs``), so arrays on the ``-`` strand are sliced as
    their reverse complement.  In that frame the slice starts at the forward
    *end*, so panel order is the reverse of ``unit_index`` order.
    """
    ordered = sorted(members, key=lambda unit: int(unit["unit_index"]))
    return list(reversed(ordered)) if array["strand"] == "-" else ordered


def representative_unit(members: list[dict[str, str]]) -> dict[str, str]:
    """The unit with the largest ``|dev_from_canonical|`` (central one on ties).

    For a purely canonical array every deviation is ~0 and this returns a central
    unit; for a shifted or inverted array it returns the most extreme unit, which
    is the biologically interesting panel to show.
    """
    ordered = sorted(members, key=lambda unit: int(unit["unit_index"]))
    if not ordered:
        return {}
    middle = (len(ordered) - 1) / 2
    scored = [(abs(int(unit["dev_from_canonical"])), -abs(index - middle), index)
              for index, unit in enumerate(ordered)]
    return ordered[max(scored)[2]]


def normalise_slice_header(slice_fa: Path, name: str) -> None:
    """Rewrite the slice header to ``name``.

    ``samtools faidx -i`` appends ``/rc`` to the sequence name, which ``andro``
    turns into a sub-directory of its plot path and then fails on
    (``FileNotFoundError: .../<name>/rc_0-45051.png``).  Renaming the record keeps
    the panel filenames predictable for both orientations.
    """
    lines = slice_fa.read_text().splitlines()
    if not lines:
        return
    lines[0] = f">{name}"
    slice_fa.write_text("\n".join(lines) + "\n")


def make_dotplots(units: list[dict[str, str]], arrays: list[dict[str, str]],
                  out_dir: Path = DOTPLOT_DIR,
                  max_span: int = MAX_DOTPLOT_SPAN) -> list[Path]:
    """Slice the chosen arrays with ``samtools faidx`` and run ``andro -p ref``.

    ``andro`` draws one panel per rDNA unit, so every panel of every chosen array
    lands in ``tmp/dotplots/panels/<slug>/`` and only the most deviant unit of
    each array is published as ``figD<n>_<class>.png``.
    """
    picks = pick_exemplars(units, arrays, max_span)
    paths = assembly_paths()
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp_dir = config.TMP_DIR / "dotplots"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    written: list[Path] = []
    manifest: list[dict[str, object]] = []
    for order, (label, (array, members, span, kinds)) in enumerate(picks.items(),
                                                                  start=1):
        tag = array["tag"]
        fasta = paths.get(tag, "")
        if not fasta:
            print(f"  [skip] {label}: no FASTA for {tag}", file=sys.stderr)
            continue
        region = f"{array['contig']}:{array['array_start']}-{array['array_end']}"
        reverse = array["strand"] == "-"
        slug = figure_slug(label, tag)
        slice_fa = tmp_dir / f"{slug}.fa"
        features = tmp_dir / f"{slug}.features.bed"
        log_path = tmp_dir / f"{slug}.log"
        panels_dir = tmp_dir / "panels" / slug
        panels_dir.mkdir(parents=True, exist_ok=True)

        faidx_cmd = [config.SAMTOOLS_BIN, "faidx"]
        if reverse:
            faidx_cmd.append("-i")   # reverse complement, exactly like Stage 2
        faidx_cmd += [fasta, region]
        with open(slice_fa, "w") as handle:
            sliced = subprocess.run(faidx_cmd, stdout=handle,
                                    stderr=subprocess.PIPE, text=True,
                                    check=False)
        if sliced.returncode != 0 or slice_fa.stat().st_size == 0:
            print(f"  [fail] samtools faidx {region}: {sliced.stderr.strip()}",
                  file=sys.stderr)
            continue
        normalise_slice_header(slice_fa, region)

        andro = subprocess.run([config.ANDRO_BIN, "-p", "ref",
                                "-d", str(panels_dir), "-o", str(features),
                                str(slice_fa)],
                               stderr=subprocess.PIPE, text=True, check=False)
        log_path.write_text(andro.stderr or "")
        if andro.returncode != 0:
            print(f"  [fail] andro on {region} (see {log_path})", file=sys.stderr)
            continue

        panels = sorted(panels_dir.glob(f"{region}_*.png"),
                        key=lambda p: int(p.stem.rsplit("_", 1)[1].split("-")[0]))
        target = representative_unit(members)
        ordered = panel_members(array, members)
        index = 0
        for rank, unit in enumerate(ordered):
            if target and unit["unit_index"] == target["unit_index"]:
                index = rank
                break
        published = ""
        if panels:
            source = panels[min(index, len(panels) - 1)]
            published_path = out_dir / f"figD{order}_{label}.png"
            published_path.write_bytes(source.read_bytes())
            written.append(published_path)
            published = published_path.name
        else:
            print(f"  [warn] andro produced no panel for {region}", file=sys.stderr)

        manifest.append({
            "figure": f"figD{order}", "class": label, "tag": tag,
            "chr": array["chr"], "contig": array["contig"],
            "start": array["array_start"], "end": array["array_end"],
            "span_bp": span, "n_units": len(members), "strand": array["strand"],
            "orientation": "reverse_complement" if reverse else "forward",
            "canonical": kinds.get("Canonical", 0),
            "length_shift": kinds.get("Length shift", 0),
            "inversion": kinds.get("Inversion", 0),
            "shown_unit_index": target.get("unit_index", ""),
            "shown_unit_len": target.get("unit_len", ""),
            "shown_unit_dev_bp": target.get("dev_from_canonical", ""),
            "n_panels": len(panels), "slice_fa": str(slice_fa),
            "panels_dir": str(panels_dir), "published": published,
        })
        print(f"  figD{order} {label}: {tag} {region} ({span:,} bp, "
              f"{len(panels)} panel(s), published {published or 'none'})")

    if manifest:
        with open(out_dir / "dotplots.tsv", "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(manifest[0]),
                                    delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(manifest)
    return written


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def _self_test() -> int:
    """Assert the figure helpers on synthetic data (``--self-test``)."""
    checks: list[bool] = []

    def check(name: str, got: object, want: object) -> None:
        ok = got == want
        checks.append(ok)
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}"
              + ("" if ok else f"  (got {got!r}, want {want!r})"))

    check("slug strips '#' and '.'", figure_slug("canonical", "NA1#1#CM1.1"),
          "canonical_NA1_1_CM1_1")
    check("p_label small", p_label(1.2e-9), "p = 1.2e-09")
    check("p_label nan", p_label(float("nan")), "p = n/a")
    check("p_label zero", p_label(0.0), "p < 1e-300")

    base = {"tag": "T1", "chr": "chr13", "strand": "+", "array_id": "0",
            "n_units": "3", "array_span": "100000", "array_start": "1",
            "array_end": "100000", "contig": "T1#1#c1", "status": "Complete"}
    units = [
        {"tag": "T1", "contig": "T1#1#c1", "strand": "+", "array_id": "0",
         "unit_index": str(i), "unit_len": "44838", "dev_from_canonical": "0",
         "len_reliable": "True", "length_shifted": "False", "chr": "chr13",
         "status": "Complete", "array_n_units": "3", "superpopulation": "EUR",
         "assembly_method": "hifiasm", "phasing": "trio", "unit_class": ""}
        for i in range(3)
    ]
    arrays = [base]
    codes, spans, max_units = unit_class_matrix(
        [(base, units)])
    check("matrix shape", codes.shape, (1, 3))
    check("all canonical -> code 0", codes.tolist(), [[0, 0, 0]])
    check("span captured", spans.tolist(), [100000.0])

    big = dict(base, array_span="900000", tag="T2")
    picks = pick_exemplars(units, arrays + [big], max_span=500_000)
    check("oversized array excluded", sorted(picks), ["canonical"])
    check("canonical pick is the compact array", picks["canonical"][0]["tag"], "T1")

    shifted_units = [dict(u, unit_len="40000", dev_from_canonical="-4838",
                          length_shifted="True") for u in units]
    picks = pick_exemplars(shifted_units, arrays)
    check("length-shift pick found", "length_shift" in picks, True)
    check("shifted units counted", picks["length_shift"][3]["Length shift"], 3)

    inverted = [dict(u, strand="-", length_shifted="False",
                     dev_from_canonical="0") for u in units]
    picks = pick_exemplars(inverted, [dict(base, strand="-")])
    check("inversion pick found", "inversion" in picks, True)
    check("inversions counted", picks["inversion"][3]["Inversion"], 3)

    lo, hi = wilson_ci(28, 62)
    check("wilson 28/62", (round(lo, 3), round(hi, 3)), (0.334, 0.575))

    synthetic_cnv: list[dict[str, str]] = []
    synthetic_sv: list[dict[str, str]] = []
    for analysis, test, trait in STAT_KEYS:
        row = {"analysis": analysis, "test": test, "trait": trait,
               "p_value": "0.01", "n_a": "100", "effect": "1.0"}
        (synthetic_sv if analysis.startswith("shift_")
         else synthetic_cnv).append(row)
    check("all figure lookup keys resolve",
          missing_stat_keys(synthetic_cnv, synthetic_sv), [])
    check("hifiasm-only primary diploid key",
          stat_p(synthetic_cnv, "cnv_superpopulation",
                 "kruskal_wallis", "diploid_total_cnv"), 0.01)
    check("legacy pooled/hifiasm-only duplicate key absent",
          math.isnan(stat_p(synthetic_cnv, "cnv_superpopulation_hifiasm_only",
                            "kruskal_wallis", "diploid_total_cnv")), True)
    check("all-assigned sensitivity key",
          stat_p(synthetic_cnv, "cnv_chromosome_all_assigned_sensitivity",
                 "kruskal_wallis", "array_cnv_all_assigned"), 0.01)
    check("first/interior key",
          stat_p(synthetic_sv, "shift_first_vs_interior_unit",
                 "fisher_exact"), 0.01)

    passed = sum(checks)
    print(f"  {passed}/{len(checks)} checks passed")
    return 0 if passed == len(checks) else 1


def main(argv: list[str] | None = None) -> int:
    """Run Stage 4B: write Figures A/B/C and the representative dotplots."""
    parser = argparse.ArgumentParser(
        description="Stage 4B -- publication figures for the 45S rDNA cohort")
    parser.add_argument("--units", type=Path, default=UNITS_TABLE)
    parser.add_argument("--arrays", type=Path, default=ARRAY_TABLE)
    parser.add_argument("--cnv", type=Path, default=CNV_TABLE)
    parser.add_argument("--stats-cnv", type=Path, default=STATS_CNV_TABLE)
    parser.add_argument("--stats-sv", type=Path, default=STATS_SV_TABLE)
    parser.add_argument("--out-dir", type=Path, default=FIG_DIR)
    parser.add_argument("--skip-dotplots", action="store_true")
    parser.add_argument("--only-dotplots", action="store_true")
    parser.add_argument("--self-test", action="store_true",
                        help="run the logic self-test and exit")
    args = parser.parse_args(argv)
    if args.self_test:
        return _self_test()

    units = read_tsv(args.units)
    arrays = read_tsv(args.arrays)
    cnv = read_tsv(args.cnv)
    stats_cnv = read_tsv(args.stats_cnv) if args.stats_cnv.is_file() else []
    stats_sv = read_tsv(args.stats_sv) if args.stats_sv.is_file() else []
    if not stats_cnv:
        print(f"warning: {args.stats_cnv} missing -- run src.stats_profile first; "
              "p-value annotations will read 'p = n/a'", file=sys.stderr)
    missing = missing_stat_keys(stats_cnv, stats_sv)
    if missing:
        print("warning: figure lookup keys missing from the Stage 4A tables: "
              + ", ".join(missing), file=sys.stderr)
    else:
        print(f"all {len(STAT_KEYS)} figure lookup keys present in "
              "stats_cnv.tsv / stats_sv.tsv")
    setup_style()

    written: list[Path] = []
    if not args.only_dotplots:
        print("figure A: assembly QC ...")
        written += figure_a(arrays, stats_cnv, args.out_dir)
        print("figure B: copy-number distributions ...")
        written += figure_b(arrays, cnv, stats_cnv, args.out_dir)
        print("figure C: intra-array waterfall ...")
        written += figure_c(units, arrays, stats_sv, args.out_dir)
    if not args.skip_dotplots:
        print("representative dotplots (andro -p ref) ...")
        written += make_dotplots(units, arrays, out_dir=args.out_dir / "dotplots")

    for path in written:
        print(f"wrote {path}")
    print(f"{len(written)} file(s) written")
    return 0


if __name__ == "__main__":  # pragma: no cover - CLI entry point
    raise SystemExit(main())
