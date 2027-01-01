#!/bin/bash
set -eo pipefail
here=$(cd "$(dirname "$0")" && pwd)
g=$(cd "$here/../.." && pwd)
p=$(cd "$g/../solo16" && pwd)
s=$p/universal/search
v=$(mktemp -d)
echo "Working directory $v"
cp "$s"/{weightcap.py,general.py,global.cc,weight.cc,weightkink.py,blkcvx.py,gpeaks.py} "$v"
cd "$v"
patch -p1 < "$g/tier/fit.patch"
cp weightcap.py diagwt.py
patch diagwt.py < "$here/diag.patch"
cp "$g"/diamond/{expr.py,table.json} .
cp "$g"/tapered/fit.npz .
export PYTHONPATH=$p:$here OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -march=native -ffast-math -fPIC -shared global.cc -o global.so
g++ -O3 -march=native -ffast-math -fPIC -shared weight.cc -o weightscan.so
cp "$here/screen.py" .
for i in ${TESTS:-2}; do
    NAME=dres$i UB=5 E=.00$i FMT=4 python -uB screen.py "$g"
done
