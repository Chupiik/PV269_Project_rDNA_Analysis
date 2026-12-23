"""Project-wide constants for the 45S rDNA characterisation pipeline.

This module is the single source of truth for paths, tool binaries,
and biological/vocabulary constants. Values were checked on
MetaCentrum on 2026-12-01.

Import it instead of hard-coding paths in scripts:

    from src.config import ANDRO_BIN, CANONICAL_UNIT_LEN, SUPERPOP_MAP
"""

from __future__ import annotations

import os
import shutil
import warnings
from pathlib import Path

# --------------------------------------------------------------------------- #
# Layout
# --------------------------------------------------------------------------- #
PROJECT_DIR = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = PROJECT_DIR / "scripts"
RESULTS_DIR = PROJECT_DIR / "results"
BED_DIR = RESULTS_DIR / "bed"
TABLES_DIR = RESULTS_DIR / "tables"
FIGURES_DIR = RESULTS_DIR / "figures"
QC_DIR = RESULTS_DIR / "qc"
LOGS_DIR = PROJECT_DIR / "logs"
TMP_DIR = PROJECT_DIR / "tmp"

# --------------------------------------------------------------------------- #
# External (READ-ONLY) data
# --------------------------------------------------------------------------- #
#: Override with the DATA_DIR environment variable (absolute path).
DATA_DIR = Path(
    os.environ.get("DATA_DIR") or "/storage/brno2/home/patrik-chupac/diploma/data"
)
ASSEMBLY_DIR = DATA_DIR / "assembly"
METADATA_DIR = DATA_DIR / "metadata"

ASSEMBLIES_INDEX = METADATA_DIR / "assemblies_index.csv"
SAMPLE_METADATA = METADATA_DIR / "hprc_release2_sample_metadata.csv"

#: T2T-CHM13 used as the chromosome-label donor in Stage 3 (PanSN headers).
CHM13_FASTA = ASSEMBLY_DIR / "chm13v2.0_maskedY_rCRS.fa.PanSN.fa.gz"

# --------------------------------------------------------------------------- #
# Tools -- resolution order: env var -> Project-local venv -> conda env -> PATH
# --------------------------------------------------------------------------- #
#: Absolute paths of the conda environments we depend on. These are hard-coded
#: on purpose and are tried *before* anything derived from ``Path.home()``:
#: inside a PBS job ``$HOME`` is not guaranteed to be the login-shell home, so
#: ``Path.home()/miniconda3/...`` can silently miss and the tool then degrades to
#: a bare name that does not exist on a worker node. That is exactly how the
#: Stage 1 pilot (job 26260150) died in ``screen_minimap2`` with
#: ``exit=127`` / ``bash: line 1: minimap2: command not found``.
CONDA_BASE_BIN = Path("/storage/brno2/home/patrik-chupac/miniconda3/bin")
#: `pv269` conda env -- exists only to provide minimap2 (2.31-r1302).
CONDA_PV269_BIN = Path("/storage/brno2/home/patrik-chupac/miniconda3/envs/pv269/bin")

#: MetaCentrum module providing minimap2 2.22-r1101, used by PBS jobs as a
#: fallback when the conda binary above is unavailable (single source of truth
#: for the module string; scripts read it from here).
MINIMAP2_MODULE = "minimap2/2.22-gcc-10.2.1-ppphn7y"


def _resolve_tool(
    env_var: str,
    candidates: list[Path],
    name: str,
    *,
    warn_on_bare: bool = False,
) -> str:
    """Resolve a tool to an absolute path, preferring an explicit env override.

    Resolution order: ``$<env_var>`` -> ``candidates`` (absolute paths first)
    -> ``shutil.which(name)``. If nothing is found the bare ``name`` is returned
    so the caller fails loudly later (bedtools is legitimately bare: PBS jobs
    ``module add`` it). Tools that must never be bare on a worker node pass
    ``warn_on_bare=True``, which emits a :class:`RuntimeWarning` instead of
    failing silently.
    """
    override = os.environ.get(env_var)
    if override:
        return override
    for candidate in candidates:
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return str(candidate)
    found = shutil.which(name)
    if found:
        return found
    if warn_on_bare:
        warnings.warn(
            f"{name}: no executable found via ${env_var}, "
            f"[{', '.join(str(c) for c in candidates)}] or PATH -- returning the "
            f"bare name {name!r}, which fails with exit=127 on compute nodes that "
            f"do not have it on PATH. `module add {name}` or set ${env_var}.",
            RuntimeWarning,
            stacklevel=2,
        )
    return name


ANDRO_BIN = _resolve_tool(
    "ANDRO_BIN",
    [
        PROJECT_DIR / ".envs" / "andro" / "bin" / "andro",
        CONDA_BASE_BIN / "andro",
        Path.home() / "miniconda3" / "bin" / "andro",
    ],
    "andro",
)

MINIMAP2_BIN = _resolve_tool(
    "MINIMAP2_BIN",
    [
        CONDA_PV269_BIN / "minimap2",
        Path.home() / "miniconda3" / "envs" / "pv269" / "bin" / "minimap2",
        CONDA_BASE_BIN / "minimap2",
        Path.home() / "miniconda3" / "bin" / "minimap2",
    ],
    "minimap2",
    warn_on_bare=True,   # a bare "minimap2" is what killed job 26260150
)

SAMTOOLS_BIN = _resolve_tool(
    "SAMTOOLS_BIN",
    [
        CONDA_BASE_BIN / "samtools",
        Path.home() / "miniconda3" / "bin" / "samtools",
    ],
    "samtools",
    warn_on_bare=True,
)

#: bedtools is provided by the module ``bedtools2/2.30.0-gcc-10.2.1-5acjqve``;
#: jobs must `module load` it, so on the login node this may be a bare name.
BEDTOOLS_BIN = _resolve_tool("BEDTOOLS_BIN", [], "bedtools")

#: Reference bundled with andro (44,838 bp), located inside the venv.
#: Any Python 3 version of the venv is accepted; 3.14 is the tested default.
_ANDRO_LIB = PROJECT_DIR / ".envs" / "andro" / "lib"
_REFERENCE_IN_LIB = Path("site-packages") / "andro" / "ref" / "KY962518-ROT.fa"
ANDRO_REFERENCE = next(
    iter(sorted(_ANDRO_LIB.glob(f"python3.*/{_REFERENCE_IN_LIB}"))),
    _ANDRO_LIB / "python3.14" / _REFERENCE_IN_LIB,
)

# --------------------------------------------------------------------------- #
# Biology
# --------------------------------------------------------------------------- #
#: Length of the canonical 45S repeat unit (`KY962518-ROT`), in bp.
CANONICAL_UNIT_LEN = 44_838
#: Canonical 45S transcribed region length in the reference, in bp.
CANONICAL_45S_LEN = 13_331
#: Tolerated fractional deviation from CANONICAL_UNIT_LEN for "canonical" units.
UNIT_LEN_TOLERANCE = 0.10
#: Acrocentric chromosomes carrying 45S rDNA arrays.
ACROCENTRIC_CHROMS = ("chr13", "chr14", "chr15", "chr21", "chr22")
#: Label for complete arrays lacking a unique q-arm anchor (kept in totals).
UNASSIGNED_LABEL = "acrocentric_unassigned"

# --------------------------------------------------------------------------- #
# Stage 3 -- T2T-CHM13 array landmarks (derived, see below)
# --------------------------------------------------------------------------- #
#: Distance from an rDNA array to the Distal Junction anchor (telomeric side).
DJ_FLANK_LEN = 380_000
#: Distance from an rDNA array to the Proximal Junction anchor (centromeric side).
PJ_FLANK_LEN = 207_000
#: Units whose length deviates from canonical by more than this are "shifted".
CANONICAL_UNIT_TOLERANCE_BP = 1_000
#: CHM13 rDNA array intervals, 0-based half-open ``(start, end)``.
#: Derived with ``python3 scripts/diagnostics/define_chm13_arrays.py`` (minimap2
#: ``-x asm20`` of KY962518-ROT vs each whole acrocentric chromosome); the arrays
#: are all on the ``+`` strand and within 6 Mb of the p-arm telomere.
#: Re-derivation table: ``results/qc/chm13_rdna_arrays.tsv``.
CHM13_RDNA_ARRAYS: dict[str, tuple[int, int]] = {
    "chr13": (5_770_551, 9_347_981),     #  3.58 Mb, ~80 units
    "chr14": (2_099_541, 2_817_834),     #  0.72 Mb, ~16 units
    "chr15": (2_506_446, 4_707_425),     #  2.20 Mb, ~49 units
    "chr21": (3_108_302, 5_604_641),     #  2.50 Mb, ~56 units
    "chr22": (4_793_798, 5_720_638),     #  0.93 Mb, ~21 units
}
#: Minimum length of a unique (MAPQ >= QARM_ANCHOR_MIN_MAPQ) q-arm alignment.
QARM_ANCHOR_MIN_LEN = 100_000
#: Minimum MAPQ for an alignment to count as "unique" (repeats map at MAPQ 0).
QARM_ANCHOR_MIN_MAPQ = 20
#: Contig end within this distance of an array edge => the array is truncated.
TRUNCATION_MARGIN = 50_000



#: andro BED feature that marks one repeat unit (level 0 in FEATURE_LEVEL).
UNIT_FEATURE = "RDNA"
#: Suffix andro appends to features of incomplete units (``--partial`` only).
PARTIAL_SUFFIX = "_inc"

# --------------------------------------------------------------------------- #
# Vocabulary
# --------------------------------------------------------------------------- #
#: 1000G/HPRC population abbreviation -> superpopulation.
SUPERPOP_MAP: dict[str, str] = {
    # AFR
    "ACB": "AFR", "ASW": "AFR", "ESN": "AFR", "GWD": "AFR", "LWK": "AFR",
    "MSL": "AFR", "YRI": "AFR", "ASL": "AFR", "MKK": "AFR",
    # AMR
    "CLM": "AMR", "MXL": "AMR", "PEL": "AMR", "PUR": "AMR",
    # EAS
    "CDX": "EAS", "CHB": "EAS", "CHS": "EAS", "JPT": "EAS", "KHV": "EAS",
    # EUR
    "CEU": "EUR", "FIN": "EUR", "GBR": "EUR", "IBS": "EUR", "TSI": "EUR",
    # SAS
    "BEB": "SAS", "GIH": "SAS", "ITU": "SAS", "PJL": "SAS", "STU": "SAS",
}

#: Values that must never be treated as a superpopulation.
UNASSIGNED_POPULATIONS = frozenset({"", "N/A", "NA", "nan", "None"})

SUPERPOP_ORDER = ("AFR", "AMR", "EAS", "EUR", "SAS")


def superpopulation(population_abbreviation: str) -> str:
    """Map a population abbreviation to one of AFR/AMR/EAS/EUR/SAS or 'unassigned'."""
    key = (population_abbreviation or "").strip()
    if key in UNASSIGNED_POPULATIONS:
        return "unassigned"
    return SUPERPOP_MAP.get(key, "unassigned")


# --------------------------------------------------------------------------- #
# Self-check: `PYTHONPATH=. python -m src.config` prints the resolved tool paths
# --------------------------------------------------------------------------- #
def _tool_table() -> list[tuple[str, str]]:
    """Return ``(constant, resolved value)`` pairs for every resolved tool."""
    return [
        ("ANDRO_BIN", ANDRO_BIN),
        ("MINIMAP2_BIN", MINIMAP2_BIN),
        ("SAMTOOLS_BIN", SAMTOOLS_BIN),
        ("BEDTOOLS_BIN", BEDTOOLS_BIN),
        ("ANDRO_REFERENCE", str(ANDRO_REFERENCE)),
        ("MINIMAP2_MODULE", MINIMAP2_MODULE),
    ]


if __name__ == "__main__":  # pragma: no cover - manual diagnostics only
    print(f"{'constant':16s} {'status':9s} value")
    for _const, _value in _tool_table():
        if _const.endswith("_MODULE"):
            _status = "module"
        elif not os.path.isabs(_value):
            _status = "bare name"      # only OK inside a job that module-loads it
        elif _const.endswith(("_REFERENCE", "_FASTA")):
            _status = "ok" if Path(_value).is_file() else "MISSING"
        elif Path(_value).is_file() and os.access(_value, os.X_OK):
            _status = "ok"
        else:
            _status = "MISSING"
        print(f"{_const:16s} {_status:9s} {_value}")

