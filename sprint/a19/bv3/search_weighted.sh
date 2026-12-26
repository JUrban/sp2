#!/bin/bash
# Run from sprint/a19/bv3 on a single pinned core with OPENBLAS_NUM_THREADS=1.
set -eu
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python_bin=../../../venv/bin/python
mkdir -p work certificates
if [ ! -x bv3 ]; then
  "$python_bin" -c 'from strong_verifier import compile_checker;compile_checker("bv3")'
fi
n=$1
c=$2
degree=$3
steps=$4
tag=work/s${n}_${c}_${degree}
echo "search n=$n c=$c degree=$degree steps=$steps"
date -u
"$python_bin" -u discover.py "$n" "$degree" "$c" "$tag" --weighted --tm 5e-6 --steps "$steps" > "$tag.log" 2>&1 || tail -n 10 "$tag.log"
"$python_bin" -u polish.py "$tag.npz" "${tag}_p" --tm 5e-6 > "${tag}_p.log" 2>&1 || tail -n 10 "${tag}_p.log"
"$python_bin" -u weighted_fit.py "$n" "${tag}_p.json" --margin 5e-6 --points "$c" --mode weighted > "${tag}_f.log" 2>&1 || tail -n 10 "${tag}_f.log"
tail -n 4 "${tag}_f.log"
date -u
