#!/bin/bash
set -eu
here=$(cd "$(dirname "$0")" && pwd)
g=$(cd "$here/../../.." && pwd)
old=$g/mean280/link/reprice
p=$(cd "$g"/../solo16 && pwd)
s=$p/universal/search
v=$(mktemp -d)
echo "Working directory $v"
cp "$s"/{weightcap.py,general.py,global.cc,weight.cc,weightkink.py,blkcvx.py,gpeaks.py} "$v"
cd "$v"
patch -p1 < "$g/tier/fit.patch"
patch -p1 < "$old/add.patch"
cp "$g"/diamond/{expr.py,table.json} .
cp "$g"/tier/fit.npz .
cp "$old"/fit.py "$here"/addon.py .
export PYTHONPATH=$p OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -march=native -ffast-math -fPIC -shared global.cc -o global.so
g++ -O3 -march=native -ffast-math -fPIC -shared weight.cc -o weightscan.so
for i in 0 1 2 3 4 5; do
    MEAN=$i EXTRA=1 python -uB fit.py
done
