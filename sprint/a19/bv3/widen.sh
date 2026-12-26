#!/bin/bash
# Warm start a wider cutoff using the first 0.505 seed.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python_bin=../../../venv/bin/python
mkdir -p work certificates
if [ ! -x bv3 ]; then
  "$python_bin" -c 'from strong_verifier import compile_checker;compile_checker("bv3")'
fi
n=$1
c=$2
steps=$3
tag=work/w${n}_${c}
if [ ! -f "work/p$n.npz" ]; then
    "$python_bin" -u discover.py "$n" 12 .505 "work/d$n" --tm 5e-6 --steps 40 >"work/d$n.log" 2>&1
    "$python_bin" -u polish.py "work/d$n.npz" "work/p$n" --tm 2e-6 >"work/p$n.log" 2>&1
fi
echo "search n=$n c=$c steps=$steps"
date -u
"$python_bin" -u discover.py "$n" 12 "$c" "$tag" --seed "work/p$n.npz" --weighted --tm 5e-6 --steps "$steps" >"$tag.log" 2>&1
"$python_bin" -u polish.py "$tag.npz" "${tag}_p" --tm 5e-6 --steps 36 >"${tag}_p.log" 2>&1
"$python_bin" -u weighted_fit.py "$n" "${tag}_p.json" --margin 5e-6 --points "$c" --mode weighted >"${tag}_f.log" 2>&1
tail -n 4 "${tag}_f.log"
date -u
