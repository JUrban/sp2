#!/bin/bash
# Optional numerical reconstruction only. The proof uses check.sh.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
jobs=${1:-4}
[[ "$jobs" =~ ^([1-9]|1[0-9]|20)$ ]] || exit 1
export LC_ALL=C
export D16_PROGRAM=$(cd "$(dirname "$0")" && pwd)
export D16_OUT=$(mktemp -d)
echo "Fitting under $D16_OUT"
cd "$D16_OUT"
(
for m in 240 270 275 275.19 275.191 276 280 320 400 450 500 517 517.4 518; do
    echo "b$m $m 69 9 4 5 density"
done
echo 'b530 530 69 11 4 5 density'
for m in 276 280;do echo "l$m $m 69 9 4 5 lower";done
for m in 276 280 320;do echo "up$m $m 69 9 4 5 upper";done
echo 'up517 517.4 69 11 4 5 upper'
echo 'pairs 0 99 9 4 5 pairs'
echo 'tmin 0 69 9 4 5 triangles'
) | xargs -P "$jobs" -n7 bash -c 'python -IB "$D16_PROGRAM/search.py" "$@" >"$1.log" 2>&1' bash
for f in *.npz;do printf '%s\n' "${f%.npz}";done |xargs python -IB "$D16_PROGRAM/export.py"
mkdir data extra
mv b*.json data/
mv l*.json u*.json t*.json extra/
sha256sum -c "$D16_PROGRAM/SHA256SUMS"
