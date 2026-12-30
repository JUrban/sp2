#!/bin/bash
# Compare all proof calculations on freshly read rational input.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$(dirname "$0")"
jobs=${1:-4}
[[ "$jobs" =~ ^([1-9]|1[0-9]|20)$ ]] || exit 1
export LC_ALL=C
v=$(mktemp -d)
trap 'rm -rf "$v"' EXIT
sha256sum -c SHA256SUMS
python -IB star.py | diff -u star.log -
python -IB verify.py | diff -u verify.log -
echo 'Polynomial expansion passed'
export D16_CHECK="$v"
printf '%s\n' data/*.json extra/*.json pairs.json | xargs -P "$jobs" -n1 bash -c 'python -ISB audit.py "$0" >"$D16_CHECK/${0##*/}.audit"'
for f in data/*.json extra/*.json pairs.json; do cat "$v/${f##*/}.audit"; done | diff -u audit.log -
diff <(grep -E '^(extra|pairs|affine)' verify.log) <(grep -E '^(extra|pairs|affine)' audit.log)
echo 'Independent calculations agree'
python -ISB numbers_check.py | diff -u numbers_check.log -
echo 'Numerical comparisons passed'
