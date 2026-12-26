#!/bin/bash
# Add the normalized cyclic constraints directly in the search for a BV3 witness.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python_bin=../../../venv/bin/python
n=$1
seed=$2
power=$3
c=${4:-.625}
degree=${5:-14}
steps=${6:-10}
penalty=${7:-0}
tag=work/con${n}_${degree}_${power}_${c}
if [[ "$penalty" != 0 ]]; then tag="${tag}_${penalty}"; fi
echo "$tag"
date -u
"$python_bin" -u discover.py "$n" "$degree" "$c" "$tag" --seed "$seed" --weighted --power "$power" --penalty "$penalty" --tm 2e-6 --steps "$steps" >"$tag.log" 2>&1
"$python_bin" -u polish.py "$tag.npz" "${tag}_p" --tm 2e-6 --steps 22 >"${tag}_p.log" 2>&1
"$python_bin" -u weighted_fit.py "$n" "${tag}_p.json" --margin 2e-6 --points "$c" --mode weighted --tangent 1 --power "$power" --self-shift auto >"${tag}_f.log" 2>&1
tail -n 4 "${tag}_f.log"
date -u
