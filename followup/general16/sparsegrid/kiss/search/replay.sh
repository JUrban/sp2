#!/bin/bash
# Approximate, no interval or rational verification. Run in an empty directory.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
src=$(cd "$(dirname "$0")" && pwd)
export PYTHONPATH=$src:$src/../../transfer/search
for mod in large getact; do
    python -Bu "$src/$mod.py"
done
g++ -std=c++17 -O3 -march=native -fopenmp "$src/table.cc" -o table
OMP_NUM_THREADS="${JOBS:-2}" ./table <act.bin
for mod in modes model globalmodel fullp fourtest test4; do
    echo "$mod"
    python -Bu "$src/$mod.py"
done
