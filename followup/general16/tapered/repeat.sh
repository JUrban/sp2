#!/bin/bash
set -eu
here=$(cd "$(dirname "$0")" && pwd)
g=$(cd "$here/.."&&pwd)
p=$(cd "$g"/../solo16 && pwd)
s=$p/universal/search
v=$(mktemp -d)
echo "Working directory $v"
cp "$s"/{weightcap.py,general.py,global.cc,weight.cc,weightkink.py,blkcvx.py,gpeaks.py} "$v"
cd "$v"
patch -p1 < "$here/../tier/fit.patch"
cp "$g"/diamond/{expr.py,table.json} .
cp "$g"/tier/fit.npz .
cp "$here"/fit.py .
export PYTHONPATH=$p OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -march=native -ffast-math -fPIC -shared global.cc -o global.so
g++ -O3 -march=native -ffast-math -fPIC -shared weight.cc -o weightscan.so
if test "${ALL:-0}" = 1; then
    python -uB fit.py
else
    cp "$here"/fit.npz saved.npz
    TAG=Y RES=saved ITER=1 python -uB fit.py
    bash "$here"/export.sh new0 repeat.json
    cmp repeat.json "$here"/claim.json
    echo "Matching local certificate"
fi
