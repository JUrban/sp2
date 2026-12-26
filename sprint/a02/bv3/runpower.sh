#!/bin/bash
set -eu
py=../../../venv/bin/python
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p work
if [ ! -x bv3 ]; then "$py" -c 'from variance import compile_checker;compile_checker("bv3")'; fi
n=$1
export ALLOW=$2
degree=$3
c=$4
steps=$5
seed=()
if [ "$6" != "-" ]; then seed=(--seed "$6"); fi
tm=${7:-5e-6}
trim=${8:-0}
export POWER=${9:-18}
kmax=${10:-8}
tag=work/p${n}_${ALLOW}_${degree}_${c}_${POWER}_${kmax}
echo "$tag"
date -u
"$py" -u pdiscover.py "$n" "$degree" "$c" "$tag" --weighted "${seed[@]}" --trim "$trim" --tm "$tm" --steps "$steps" --kmax "$kmax" > "$tag.log" 2>&1 || { tail -n 10 "$tag.log"; exit 1; }
"$py" -u ppolish.py "$tag.npz" "${tag}_p" --tm "$tm" --steps 26 > "${tag}_p.log" 2>&1 || { tail -n 10 "${tag}_p.log"; exit 1; }
tail -4 "${tag}_p.log"; date -u
