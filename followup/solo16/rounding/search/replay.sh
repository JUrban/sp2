#!/usr/bin/env bash
# Run in a writable copy of the archive, inside rounding/search.
set -euo pipefail
export PYTHONPATH=$(cd ../.. && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
export IT=15 DENSE=88 H=.1875 EIG=4.e-8 SOL=qdldl
unset WIDTH GUARD RE MU Q SE
if [[ ! -f kdy.so ]];then
    g++ -O3 -march=native -ffast-math -fPIC -shared ../../cyclic/search/kdy.cc -o kdy.so
fi
run_case() {
    local i=$1
    export HARM=0 AE=8.e-6 TE=9.e-6 INIT=grid$i
    case "$i" in
      1) export PRICE=6 MODE=count; name=n;;
      3) export PRICE=145 MODE=exc; name=r;;
      6) export PRICE=.003 MODE=energy HARM=6000 AE=7.e-6 TE=8.e-6; name=z;;
      9) export PRICE=.003 MODE=energy AE=7.e-6 TE=8.e-6; name=e;;
      *) exit 2;;
    esac
    python -B export.py "solution$i" "remake-$name.json" 1
    cmp "remake-$name.json" "../$name.json"
    python -Bu find.py 59 6 6 .29 1 2 "trial$i.npz"
    python -B export.py "trial$i" "trial-$name.json" 1
    cmp "trial-$name.json" "../$name.json"
    printf 'Exact file match for %s\n' "$name"
}
if [[ $# == 0 ]];then set -- 1 3 6 9;fi
for k in "$@"; do run_case "$k";done
