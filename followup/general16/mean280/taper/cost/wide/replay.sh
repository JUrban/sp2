#!/bin/bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
s=$here/../../total/search
d=$(mktemp -d)
trap 'rm -r "$d"' EXIT
cd "$d"
cp "$s"/{kt,opt,pk,solve}.py "$s"/{edges,profile}.cc .
cp "$here"/{fit,view,trial}.py .
ln -s "$s"/../../../../angular/record/kr kr
patch -sp1 < "$here/wide.patch"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=1
export PSI=1 FLEX=3.0 LIMIT=519 K=13 FRACTION=.92 GRID=134
g++ -std=c++17 -O3 -march=native -ffast-math -fopenmp -fPIC -shared profile.cc -o p.so
for tag in q g b; do
    case "$tag" in
      q) export H=0.26666666666666666 BUD=1 FEED=.46;;
      g) export H=.3 BUD=1.01 FEED=.425;;
      b) export H=0.3333333333333333 BUD=1.023 FEED=.53;;
    esac
    cp "$here/$tag.npz" .
    python -B view.py "$tag.npz"
    python -B trial.py "$tag.npz"
done
