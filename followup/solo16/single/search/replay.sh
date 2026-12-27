#!/usr/bin/env bash
# Use a writable copy of the archive and run from single/search.
set -euo pipefail
export PYTHONPATH=$(cd ../.. && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
export H=.1875 EIG=4.e-8 SOL=qdldl DENSE=58 MODE=energy PRICE=.003 HARM=6000
export AE=6.e-6 TE=7.e-6 RE=1e-7 INIT=../../rounding/search/grid6
unset Q SE GUARD WIDTH
python -B roots.py
cmp roots-regen.json ../roots.json
echo "Root data reproduced"
python -B far.py
cmp far-regen.json ../far.json
echo 'Shifted data reproduced'
python -B export.py solution check.json 1
cmp check.json ../cyclic.json
g++ -O3 -march=native -ffast-math -fPIC -shared ../../cyclic/search/kdy.cc -o ../../rounding/search/kdy.so
python -Bu coupled.py
python -B export.py trial trial.json 1
cmp trial.json ../cyclic.json
echo 'Cyclic data reproduced'
