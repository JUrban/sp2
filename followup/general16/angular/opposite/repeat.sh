#!/bin/bash
# Refit on fixed samples. No claim of validity away from them.
set -eu
src=$(cd "$(dirname "$0")" && pwd)
export G=$(cd "$src/../.." && pwd)
p=$(cd "$G/../solo16" && pwd)
s=$p/universal/search
v=$(mktemp -d)
trap 'rm -rf "$v"' EXIT
cp "$s"/{weightcap.py,general.py,global.cc,weight.cc,weightkink.py,blkcvx.py,gpeaks.py} "$v"
cd "$v"
patch -p1 < "$G/flat/fit.patch"
cp "$G"/diamond/{expr.py,table.json} .
patch -o extended.py weightcap.py < "$src/test.patch"
cp "$src"/{exp.py,joint.py} .
export POWER=6 C0=540 NECK=.016 EPS=.025
export PYTHONPATH=$p OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -march=native -ffast-math -fPIC -shared global.cc -o global.so
g++ -O3 -march=native -ffast-math -fPIC -shared weight.cc -o weightscan.so
export EDGE=.02 TE=2.8e-5 RE=1.6e-7 SE=2.5e-6 REF=1 EIG=1.1e-8
export F=128 K=6
J=0 N=32 ABS=1e-7 OUT=basic python -Bu exp.py
J=1 N=24 ABS=8e-7 OUT=long24 python -Bu exp.py
