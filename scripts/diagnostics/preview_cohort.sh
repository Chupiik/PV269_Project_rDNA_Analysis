#!/usr/bin/env bash
# Local preview only. Uses historical QC and never calls workflow/cluster tools.
set -euo pipefail
cd "$(dirname "$0")/../.."
d=results/review
mkdir -p tmp "$d"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export TMPDIR="$PWD/tmp" MPLCONFIGDIR="$PWD/tmp/mpl-review"
python3 -m src.parse_bed --out "$d/units_master.tsv"
python3 scripts/diagnostics/preview_cohort.py
inputs=(--units "$d/units_master.tsv" --arrays "$d/array_qc.tsv" --cnv "$d/cnv_summary.tsv")
python3 -m src.stats_profile "${inputs[@]}" --out-dir "$d"
python3 -m src.plot_figures "${inputs[@]}" --stats-cnv "$d/stats_cnv.tsv" \
    --stats-sv "$d/stats_sv.tsv" --out-dir "$d/figures" --skip-dotplots
