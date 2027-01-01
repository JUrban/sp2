#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
src=$(cd "$(dirname "$0")" && pwd)
search=$src/../../../sparsegrid
export PYTHONPATH=$PWD:$src:$search/kiss/search:$search/transfer/search
python -B "$src/adapt.py"
for mod in large getact; do
    python -Bu "$mod.py"
done
g++ -std=c++17 -O3 -march=native -fopenmp table.cc -o table
OMP_NUM_THREADS="${JOBS:-2}" ./table <act.bin
python -Bu modes.py
