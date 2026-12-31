#!/usr/bin/env bash
# Run in the source tree or the matching export.
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for script in layers comparison audit
do
    python3 -ISB "$script.py" | diff -u "$script.log" -
    printf 'Passed %s\n' "$script"
done
bash ../check.sh
echo 'All 77 comparisons passed.'
