#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
python -B check.py | diff -u check.log -
python -ISB other.py | diff -u other.log -
if [[ ${FIT:-} ]]; then
    export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    p=$(mktemp -d)
    trap 'rm -rf "$p"' EXIT
    here=$PWD
    (cd "$p";python -B "$here/generate.py")
    cmp correction.json "$p/correction.json"
fi
echo 'All three corrections pass both checks.'
