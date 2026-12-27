#!/bin/bash
# Repeat the numerical fit from the previous weighted9 samples.
set -eu
dest=$(cd "$(dirname "$0")" && pwd)
p=$(cd "$dest"/../../solo16 && pwd)
s=$p/universal/search
v=$(mktemp -d)
echo "Working directory $v"
cp "$s"/{weightcap.py,general.py,global.cc,weight.cc,weightkink.py,blkcvx.py,gpeaks.py,export.py} "$dest/scope.py" "$v"
cd "$v"
export PYTHONPATH=$p OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -march=native -ffast-math -fPIC -shared global.cc -o global.so
g++ -O3 -march=native -ffast-math -fPIC -shared weight.cc -o weightscan.so
export EPS=.008 EDGE=.02 TE=2.8e-5 RE=1.6e-7 SE=2.5e-6 REF=1 EIG=1.1e-8
export DEG=77 K=9 ANG=8 IT=28 DENSE=43 CULL=0 KEEP=640 SUB=4 DUAL=.0001
INIT=$p/universal/weighted9/fit python -B scope.py 1.61 6:2:4:1 fit
python -B export.py fit claim.json
cmp claim.json "$dest/claim.json"
echo "Export reproduced"
