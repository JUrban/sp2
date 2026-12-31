#!/usr/bin/env bash
# The default verifies all inequalities reported in the paper.
# --search also repeats the independent numerical audit and reconstruction.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
for name in positive separate gauges cross radial boundary
do
    python -B "$name.py" | diff -u "$name.log" -
    printf '%s passed\n' "$name"
done
if [[ ${1:-} == --search ]]
then
    python -B audit.py
    python -B search/correct.py
fi
printf 'Spectral background checks passed.\n'
