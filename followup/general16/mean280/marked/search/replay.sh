#!/bin/bash
set -euo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
here=$(cd "$(dirname "$0")"&&pwd)
v=$(mktemp -d)
echo "Fitting under $v"
cp "$here"/{fast.py,bound_fast.cpp,fit.py,export.py,seed*.npz} "$v"
cd "$v"
g++ -O3 -march=native -ffast-math -shared -fPIC bound_fast.cpp -o bound_fast.so
for arg in '0 513' '2 517' '10 526';do
    set -- $arg
    python -uB fit.py "seed$1" "trial$1" "$2" 160 .006 35 127 -3 .81 >"fit$1.log"
    python -B export.py "trial$1" "coeff$1.json"
    if cmp "$here/../$1.json" "coeff$1.json"; then echo "Matching table $1"; fi
done
