#!/bin/bash
# Raise the degree with contacts from a previous weighted exchange.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python_bin=../../../venv/bin/python
n=$1
seed=$2
degree=$3
c=$4
tag=work/r${n}_${degree}_${c}
echo "$tag"
date -u
"$python_bin" -u discover.py "$n" "$degree" "$c" "$tag" --seed "$seed" --weighted --tm 2e-6 --steps 17 >"$tag.log" 2>&1
"$python_bin" -u polish.py "$tag.npz" "${tag}_p" --tm 2e-6 --steps 22 >"${tag}_p.log" 2>&1
"$python_bin" -u weighted_fit.py "$n" "${tag}_p.json" --margin 2e-6 --points "$c" --mode weighted --tangent 1 >"${tag}_f.log" 2>&1
tail -n 4 "${tag}_f.log"
date -u
