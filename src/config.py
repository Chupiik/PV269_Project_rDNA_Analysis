"""Project-wide constants for the 45S rDNA characterisation pipeline.

This module is the single source of truth for paths, tool binaries,
and biological/vocabulary constants. Everything here was verified
empirically on MetaCentrum on 2026-12-01 (see memory-bank/techContext.md).

Import it instead of hard-coding paths in scripts:

    from src.config import ANDRO_BIN, CANONICAL_UNIT_LEN, SUPERPOP_MAP
"""

from __future__ import annotations

import os
import shutil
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
DATA_DIR = Path("/storage/brno2/home/patrik-chupac/diploma/data")
ASSEMBLY_DIR = DATA_DIR / "assembly"
METADATA_DIR = DATA_DIR / "metadata"

ASSEMBLIES_INDEX = METADATA_DIR / "assemblies_index.csv"
SAMPLE_METADATA = METADATA_DIR / "hprc_release2_sample_metadata.csv"

#: T2T-CHM13 used as the chromosome-label donor in Stage 3 (PanSN headers).
CHM13_FASTA = ASSEMBLY_DIR / "chm13v2.0_maskedY_rCRS.fa.PanSN.fa.gz"

# --------------------------------------------------------------------------- #
# Tools -- resolution order: env var -> Project-local venv -> PATH
# --------------------------------------------------------------------------- #
def _resolve_tool(env_var: str, candidates: list[Path], name: str) -> str:
    """Resolve a tool to an absolute path, preferring an explicit env override."""
    override = os.environ.get(env_var)
    if override:
        return override
    for candidate in candidates:
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return str(candidate)
    found = shutil.which(name)
    return found if found else name  # let the caller fail loudly later


ANDRO_BIN = _resolve_tool(
    "ANDRO_BIN",
    [
        PROJECT_DIR / ".envs" / "andro" / "bin" / "andro",
        Path.home() / "miniconda3" / "bin" / "andro",
    ],
    "andro",
)

MINIMAP2_BIN = _resolve_tool(
    "MINIMAP2_BIN",
    [
        Path.home() / "miniconda3" / "envs" / "pv269" / "bin" / "minimap2",
        Path.home() / "miniconda3" / "bin" / "minimap2",
    ],
    "minimap2",
)

SAMTOOLS_BIN = _resolve_tool(
    "SAMTOOLS_BIN",
    [Path.home() / "miniconda3" / "bin" / "samtools"],
    "samtools",
)

#: bedtools is provided by the module ``bedtools2/2.30.0-gcc-10.2.1-5acjqve``;
#: jobs must `module load` it, so on the login node this may be a bare name.
BEDTOOLS_BIN = _resolve_tool("BEDTOOLS_BIN", [], "bedtools")

#: Reference bundled with andro (44,838 bp), located inside the venv.
ANDRO_REFERENCE = (
    PROJECT_DIR
    / ".envs"
    / "andro"
    / "lib"
    / "python3.14"
    / "site-packages"
    / "andro"
    / "ref"
    / "KY962518-ROT.fa"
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
