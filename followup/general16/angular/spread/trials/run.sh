#!/bin/bash
set -euo pipefail
where=$(cd "$(dirname "$0")" && pwd)
ang=$(cd "$where"/../.. && pwd)
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
cd "$dir"
cp "$where"/*.{npz,py} .
cp "$ang"/search/{pk,kt,opt}.py "$ang"/search/profile.cc .
ln -s "$ang"/record/kr kr
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=1 RANK=1
g++ -std=c++17 -O3 -march=native -ffast-math -fopenmp -fPIC -shared profile.cc -o p.so
python -B pulses.py
python -B variance.py 6910
for v in "d 1 .3 500" "z 1 .3 500" "ac 1 .3 50" "ac 0 .3 50"; do
    echo "$v"
    python -B trial.py case.npz $v
done
