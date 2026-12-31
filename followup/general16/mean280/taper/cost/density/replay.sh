#!/bin/bash
set -eu
here=$(cd "$(dirname "$0")" && pwd)
g=$(cd "$here/../../../.." && pwd)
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
cp "$g"/tapered/fit.npz .
cp "$here"/{fit,addon}.py .
export PYTHONPATH=$p OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -march=native -ffast-math -fPIC -shared global.cc -o global.so
g++ -O3 -march=native -ffast-math -fPIC -shared weight.cc -o weightscan.so
sed -i 's|self.price @ nu/N|self.price @ nu/N + addon.intercept() @ self.pi/N|' weightcap.py
if [[ $# -gt 0 ]];then
    python -uB fit.py "$@"
else
    python -uB fit.py 10000,1,0,0,0 515,1,0,0,0 525,1,0,0,0 535,1,0,0,0
    python -uB fit.py 520,2,0,0,0 530,2,0,0,0 540,2,0,0,0
    python -uB fit.py 515,2,0,0,1 525,2,0,0,1 535,2,0,0,1
fi
