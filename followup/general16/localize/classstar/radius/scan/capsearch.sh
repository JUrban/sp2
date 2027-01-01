#!/bin/bash
# Optional numerical discovery of block.txt in a scratch directory already
# prepared by the parent trial.sh.  Run from that scratch directory.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
src=$(cd "$(dirname "$0")"/.. && pwd)
search=$src/../../../sparsegrid
mkdir captest
cd captest
export PYTHONPATH=$PWD:$src:$search/kiss/search:$search/transfer/search
sed '/def make():/,/return \[/c\def make():\n    return [X[X@y==10],A[A@y==8],X[X@y==8]]' "$src/lens.py" >large.py
python -Bu large.py
python -Bu "$src/prepare.py" 3
python -Bu getact.py
g++ -std=c++17 -O3 -march=native -fopenmp table.cc -o table
OMP_NUM_THREADS="${JOBS:-2}" ./table <act.bin
python -Bu modes.py
sed 's/1\.0, 2\.0/8.,1.,1./g;s/1080/216/g' "$src/find.py" >find.py
python -Bu find.py
cp cert.txt block.txt
cp "$src"/scan/{gridspace,block}.py .
python -Bu block.py
