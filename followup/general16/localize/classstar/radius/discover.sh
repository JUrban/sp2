#!/bin/bash
# Optional numerical discovery only, run from an empty scratch directory.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
src=$(cd "$(dirname "$0")" && pwd)
search=$src/../../../sparsegrid
export PYTHONPATH=$PWD:$src:$search/kiss/search:$search/transfer/search
bash "$src/trial.sh"
python -Bu "$src/window.py"
mkdir lens
cd lens
export PYTHONPATH=$PWD:$PYTHONPATH
cp "$src/lens.py" large.py
python -Bu large.py
python -Bu "$src/prepare.py" 2
python -Bu getact.py
g++ -std=c++17 -O3 -march=native -fopenmp table.cc -o table
OMP_NUM_THREADS="${JOBS:-2}" ./table <act.bin
python -Bu modes.py
for a in narrow tight find; do
    python -Bu "$src/$a.py"
done
cp "$src/check.py" .
python -Bu check.py
