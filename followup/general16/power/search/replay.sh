#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
G=$(realpath ../..)
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
D=$(mktemp -d)
trap 'rm -rf "$D"' EXIT
cp -- *.py sweep.cc "$D/"
cd "$D"
ln -s "$G/angular/record/kr" kr
ln -s "$G/mean280/taper/total/search/fifth/final.npz" initial.npz
ln -s "$G/mean280/taper/cost/wide/b.npz" wide.npz
g++ -std=c++17 -fopenmp -O3 -march=native -ffast-math -shared -fPIC sweep.cc -o scan.so
BS=1,-1 RB=2 python audit.py
BS=1,-1 SHAPE=1 python audit.py
if [[ ${RUN:-} ]]; then
    TRIAL=7200 COUNT=4 RES=58 STEP=.7 python -uB stable.py initial tmp 0,.05,.1
    python -B report.py tmp3.npz
fi
