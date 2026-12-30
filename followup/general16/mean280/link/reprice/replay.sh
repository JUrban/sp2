#!/bin/bash
set -eu
here=$(cd "$(dirname "$0")" && pwd)
g=$(cd "$here/../../.." && pwd)
p=$(cd "$g"/../solo16 && pwd)
s=$p/universal/search
v=$(mktemp -d)
echo "Working directory $v"
cp "$s"/{weightcap.py,general.py,global.cc,weight.cc,weightkink.py,blkcvx.py,gpeaks.py} "$v"
cd "$v"
patch -p1 < "$g/tier/fit.patch"
patch -p1 < "$here/add.patch"
cp "$g"/diamond/{expr.py,table.json} .
cp "$g"/tier/fit.npz .
cp "$here"/{fit.py,addon.py} .
export PYTHONPATH=$p OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -march=native -ffast-math -fPIC -shared global.cc -o global.so
g++ -O3 -march=native -ffast-math -fPIC -shared weight.cc -o weightscan.so
for i in 0 1 4; do
    MEAN=$i EXTRA=1 python -uB fit.py
done
