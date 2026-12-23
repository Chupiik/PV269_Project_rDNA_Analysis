#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
mkdir -p tmp
export TMPDIR="$PWD/tmp" MPLCONFIGDIR="$PWD/tmp/mpl-review"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for module in coords screen_contigs qc_and_assign stats_profile plot_figures; do
    python3 -m "src.$module" --self-test
done
python3 -m unittest discover -s tests -v
for script in scripts/*.pbs scripts/diagnostics/*.sh; do bash -n "$script"; done
