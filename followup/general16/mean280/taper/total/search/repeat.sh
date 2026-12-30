#!/bin/bash
# Optional numerical reconstruction. Neither angular verification calls this.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -r "$tmp"' EXIT
cp "$here"/*.py "$here"/*.cc "$tmp"
ln -s "$here/../../../../angular/record/kr" "$tmp/kr"
cd "$tmp"
export OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=1 OMP_NUM_THREADS=5 FLEX=2. K=14 N=11
if [[ ${SOLVE:-0} == 1 ]]; then
    g++ -std=c++17 -O3 -march=native -ffast-math -fopenmp -fPIC -shared profile.cc -o p.so
fi
for k in "$@"; do
    case "$k" in
      eighth)     h=1/8;  export H=.125 STEP=.1  M=-.85;;
      twentieths) h=3/20; export H=.15  STEP=.08 M=-1.7;;
      fifth)      h=1/5;  export H=.2   STEP=.13 M=-6.0;;
      *) exit 2;;
    esac
    a="$here/$k"
    file="$a/final.npz"
    if [[ ${SOLVE:-0} == 1 ]]; then
        OUT=r python -uB repair.py "$a/source.npz" "$a/points.npy"
        file=r10.npz
    fi
    python -B make.py "$file" "$h" out.xz
    cmp <(xz -dc out.xz) <(xz -dc "$a/../../$k/certificate.json.xz")
    echo "Matched $k"
done
test "$#" -gt 0
