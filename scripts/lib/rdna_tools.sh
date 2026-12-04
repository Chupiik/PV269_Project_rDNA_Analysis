#!/bin/bash
# =============================================================================
# scripts/lib/rdna_tools.sh -- shared tool resolution for the rDNA PBS scripts
#
# Source it, never run it:   . "$PROJECT/scripts/lib/rdna_tools.sh"; rdna_init
#
# WHY THIS FILE EXISTS
#   Worker nodes have NO minimap2 on the default PATH. Stage 1 job 26260150 died
#   inside `screen_minimap2` with exit=127 / "minimap2: command not found"
#   because src.config degraded to the bare string "minimap2".
#   scripts/01_pilot_andro.pbs keeps an inline copy of that resolution logic
#   (deliberately untouched -- that script is validated); every later stage
#   sources this library instead, so there is one place to fix.
#
# PROVIDES after `rdna_init` (and `rdna_resolve_minimap2`):
#   PROJECT   absolute project root (git-ignored dirs included)
#   PY        python of the andro venv (single-threaded BLAS is exported)
#   ANDRO     andro executable
#   MINIMAP2  absolute, executable minimap2 ($MINIMAP2_BIN exported for children)
#   SAMTOOLS  absolute samtools
#   RDNA_REF  bundled KY962518-ROT reference (44,838 bp)
#   BEDTOOLS  bedtools (may be a bare name: jobs `module add` it)
# =============================================================================

# Guard against double sourcing.
if [ "${RDNA_TOOLS_LOADED:-0}" = "1" ]; then
    return 0 2>/dev/null || exit 0
fi
RDNA_TOOLS_LOADED=1

rdna_die() {
    echo "ERROR: $*" >&2
    exit 2
}

#: Absolute project root, derived from this file's location (scripts/lib/../..).
rdna_project_root() {
    cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd
}

rdna_init() {
    PROJECT="${PROJECT:-$(rdna_project_root)}"
    cd "$PROJECT" || rdna_die "cannot cd into $PROJECT"

    # numpy/pandas abort with "pthread_create failed" if BLAS spawns
    # one thread per core on a shared node -- always pin to 1.
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    export PYTHONPATH="$PROJECT${PYTHONPATH:+:$PYTHONPATH}"

    PY="${PYTHON_BIN:-$PROJECT/.envs/andro/bin/python}"
    ANDRO="${ANDRO_BIN:-$PROJECT/.envs/andro/bin/andro}"
    [ -x "$PY" ] || rdna_die "python not executable: $PY"
    [ -x "$ANDRO" ] || rdna_die "andro not executable: $ANDRO"
    # andro's siblings (mappy, biopython) live next to it; keep them on PATH.
    export PATH="$(dirname "$ANDRO"):$PATH"

    # Single source of truth for the rest: src/config.py
    MINIMAP2_MODULE=$("$PY" -c 'from src.config import MINIMAP2_MODULE; print(MINIMAP2_MODULE)')
    MINIMAP2=$("$PY" -c 'from src.config import MINIMAP2_BIN; print(MINIMAP2_BIN)')
    SAMTOOLS=$("$PY" -c 'from src.config import SAMTOOLS_BIN; print(SAMTOOLS_BIN)')
    RDNA_REF=$("$PY" -c 'from src.config import ANDRO_REFERENCE; print(ANDRO_REFERENCE)')
    BEDTOOLS=$("$PY" -c 'from src.config import BEDTOOLS_BIN; print(BEDTOOLS_BIN)')

    [ -s "$RDNA_REF" ] || rdna_die "rDNA reference missing: $RDNA_REF"
    [ -x "$SAMTOOLS" ] || rdna_die "samtools not executable: $SAMTOOLS (set \$SAMTOOLS_BIN)"
}

#: Guarantee that $MINIMAP2 is an executable ABSOLUTE path.
#: Order: $MINIMAP2_BIN -> src.config -> `module add $MINIMAP2_MODULE` -> PATH.
rdna_resolve_minimap2() {
    local cand ver dir
    for cand in "${MINIMAP2_BIN:-}" "$MINIMAP2"; do
        [ -n "$cand" ] || continue
        case "$cand" in /*) ;; *) continue ;; esac   # reject bare names outright
        if [ -x "$cand" ]; then
            MINIMAP2="$cand"
            export MINIMAP2_BIN="$MINIMAP2"            # children inherit the choice
            dir=$(dirname "$MINIMAP2")
            export PATH="$dir:$PATH"
            ver=$("$MINIMAP2" --version 2>/dev/null | head -n 1 || true)
            echo "[$(date -u +%H:%M:%S)] minimap2: $MINIMAP2 (version ${ver:-unknown})"
            return 0
        fi
    done

    if [ -n "${MINIMAP2_MODULE:-}" ] && command -v module >/dev/null 2>&1; then
        if module add "$MINIMAP2_MODULE" >/dev/null 2>&1; then
            cand=$(command -v minimap2 2>/dev/null || true)
            if [ -n "$cand" ] && [ -x "$cand" ]; then
                MINIMAP2="$cand"
                export MINIMAP2_BIN="$MINIMAP2"
                echo "[$(date -u +%H:%M:%S)] minimap2: $MINIMAP2 (module $MINIMAP2_MODULE)"
                return 0
            fi
        fi
        echo "WARNING: 'module add $MINIMAP2_MODULE' did not provide minimap2" >&2
    fi

    cand=$(command -v minimap2 2>/dev/null || true)
    if [ -n "$cand" ] && [ -x "$cand" ]; then
        MINIMAP2="$cand"
        export MINIMAP2_BIN="$MINIMAP2"
        echo "[$(date -u +%H:%M:%S)] minimap2: $MINIMAP2 (from PATH)"
        return 0
    fi

    echo "ERROR: no executable minimap2 found on this node." >&2
    echo "       tried: '${MINIMAP2:-<unset>}', \$MINIMAP2_BIN='${MINIMAP2_BIN:-<unset>}'," >&2
    echo "              module '${MINIMAP2_MODULE:-<unset>}', and PATH." >&2
    echo "       fix  : qsub -v MINIMAP2_BIN=/abs/path/to/minimap2 ..." >&2
    return 1
}

#: Print the environment banner used at the top of every job log.
#: rdna_banner "label" ["extra key=value" ...]
rdna_banner() {
    local label="$1"
    shift
    echo "=============================================================="
    echo " $label"
    echo "=============================================================="
    echo " job id      : ${PBS_JOBID:-<interactive>}"
    echo " host        : $(hostname)"
    echo " date (UTC)  : $(date -u)"
    echo " project     : $PROJECT"
    echo " andro       : $ANDRO"
    echo " python      : $PY"
    echo " scratch     : ${SCRATCHDIR:-<unset>}"
    local entry
    for entry in "$@"; do
        echo " $entry"
    done
    echo "=============================================================="
}
