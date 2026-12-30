#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for file in x570.txt x573.txt
do
   for j in {0..5}
   do
       python -IB polar.py "$file" "$j" "$tmp/direct" >/dev/null
       python -IB samples.py "$file" "$j" "$tmp/values"
       cmp "$tmp/direct" "$tmp/values"
       python -IB second.py "$tmp/values"
   done
done
echo "matched both arrays for all boxes"
