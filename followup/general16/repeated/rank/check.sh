#!/usr/bin/env bash
# Run in the source tree or the matching export.
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for f in bounds coefficients cliques
do
    python3 -ISB "$f.py" | diff -u "$f.log" -
    printf 'Passed %s\n' "$f"
done
(
    cd ../../visible
    sed '/^# Optional numerical diagnostics/,$d' check.py | python3 -IB - | diff -u <(head -1 check.log) -
)
echo 'Passed the integral contact polynomial check.'
(
    cd ../../defect/interpolate/full/even/quad/reverse
    python3 -ISB exact.py | diff -u exact.log -
)
echo 'Passed the reversed kernel comparisons.'
bash ../fourth/all/check.sh
echo 'All 74 comparisons passed.'
