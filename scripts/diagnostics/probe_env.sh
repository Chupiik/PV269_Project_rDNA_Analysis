#!/usr/bin/env bash
# ------------------------------------------------------------------
# tmp/probe_env.sh  --  READ-ONLY environment & data inventory probe
# Writes a compact text report to logs/probe_env.txt so the agent can
# inspect the environment without pulling huge directory listings into
# the context window.  Does not modify anything outside Project/.
# ------------------------------------------------------------------
set -u
OUT="$(cd "$(dirname "$0")/.." && pwd)/logs/probe_env.txt"
DATA="/storage/brno2/home/patrik-chupac/diploma/data"

exec >"$OUT" 2>&1

echo "### DATE / HOST"
date -u
hostname
echo "PBS_ENVIRONMENT=${PBS_ENVIRONMENT:-<none>}"
echo

echo "### WORKSPACE"
pwd
echo

echo "### DATA TREE (depth 2, dirs only)"
find "$DATA" -maxdepth 2 -type d 2>/dev/null | sort | head -40
echo

echo "### TOP-LEVEL SIZES (du -sh per subdir)"
du -sh "$DATA"/* 2>/dev/null
echo

echo "### FILE COUNTS PER SUBDIR"
for d in "$DATA"/*/; do
  n=$(find "$d" -maxdepth 1 -type f 2>/dev/null | wc -l)
  echo "$d : $n files"
done
echo

echo "### EXTENSION HISTOGRAM (whole data tree)"
find "$DATA" -type f 2>/dev/null | sed 's/.*\///' \
  | awk -F. 'NF>1{print "."$NF} NF==1{print "<none>"}' | sort | uniq -c | sort -rn | head -20
echo

echo "### METADATA dir"
ls -la "$DATA/metadata" 2>/dev/null | head -30
echo

echo "### ANNOTATIONS dir (first 20)"
ls -la "$DATA/annotations" 2>/dev/null | head -20
echo "annotations total files: $(ls -1 "$DATA/annotations" 2>/dev/null | wc -l)"
echo

echo "### ASSEMBLY dir (first 30 entries only)"
ls -la "$DATA/assembly" 2>/dev/null | head -30
echo "assembly total files: $(ls -1 "$DATA/assembly" 2>/dev/null | wc -l)"
echo

echo "### ASSEMBLY sub-sampling: distinct naming patterns (max 15)"
ls -1 "$DATA/assembly" 2>/dev/null | sed -E 's/[A-Z0-9]{4,}/<ID>/g' | sort | uniq -c | sort -rn | head -15
echo

echo "### PROCESSED dir (depth 2)"
find "$DATA/processed" -maxdepth 2 2>/dev/null | head -30
echo

echo "### TOOL PATHS"
for t in andro minimap2 samtools bedtools qsub qstat clean_scratch python3 conda mamba; do
  printf '%-14s %s\n' "$t" "$(command -v "$t" 2>/dev/null || echo '<NOT ON PATH>')"
done
echo

echo "### CONDA"
conda env list 2>/dev/null
echo

echo "### ENV VARS OF INTEREST"
env | grep -iE '^(PATH|CONDA|MODULE|PBS|SCRATCH|OPENBLAS|OMP)' | sort | head -20
echo

echo "### LEFTOVER BINARIES IN HOME (name match)"
find /storage/brno2/home/patrik-chupac -maxdepth 5 \( -name 'andro*' -o -name 'minimap2*' \) -not -path '*/data/*' 2>/dev/null | head -10
echo

echo "### ANDRO HELP"
if command -v andro >/dev/null 2>&1; then
  andro --help 2>&1 | head -60
  echo "--- andro version ---"
  andro --version 2>&1 | head -5
else
  echo "<andro not on PATH>"
fi
echo

echo "### MINIMAP2 VERSION"
minimap2 --version 2>&1 | head -3
echo

echo "### SAMTOOLS / BEDTOOLS VERSION"
samtools --version 2>&1 | head -3
bedtools --version 2>&1 | head -3
echo

echo "### PYTHON STACK (single-threaded BLAS)"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 --version 2>&1
python3 - <<'PY' 2>&1
import importlib
for m in ("pandas", "numpy", "scipy", "statsmodels", "matplotlib", "seaborn", "pysam", "Bio"):
    try:
        mod = importlib.import_module(m)
        print(f"{m:12s} {getattr(mod, '__version__', 'n/a')}")
    except Exception as e:
        print(f"{m:12s} MISSING ({type(e).__name__})")
PY
echo

echo "### PBS SUBMIT HOST / SCHEDULER UTILITIES"
command -v qsub qstat qdel qalter 2>/dev/null
echo

echo "### END OF REPORT"
