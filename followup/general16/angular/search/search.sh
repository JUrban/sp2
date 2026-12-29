#!/bin/bash
# Approximate replay of the search trajectory. Numerical outcomes will vary.
set -euo pipefail
source_dir=$(cd "$(dirname "$0")" && pwd)
record=$(cd "$source_dir/../record" && pwd)
dir=$(mktemp -d)
echo "Numerical files will be kept in $dir"
cp "$source_dir"/*.{py,cc,npz} "$dir"
cd "$dir"
ln -s "$record/kr" kr
unset RANK EARLY
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=5 MKL_NUM_THREADS=1
g++ -std=c++17 -O3 -march=native -ffast-math -fopenmp -fPIC -shared profile.cc -o p.so
python -B diagnose.py
g++ -std=c++17 -O3 -march=native -pthread -fno-strict-overflow -Ikr/upper_bounds debug.cpp -o debug
mkdir a b d a2
python -B kt.py 128
mv grid.npz grid128.npz
python -B kt.py 288
EARLY=1 python -B solve.py -n 13 -p a/i
python -B cert.py a/i12.npz a/t1
KISSING_THREADS=8 ./debug --neighbors <a/t1 2>a/cells
python -B - <<'PY'
from solve import *
fit=read("a/i12.npz",brief=True)
for k in (64,128,240,337,436):
    extra=np.unique(np.r_[np.arange(-128,65)/128,-1./np.arange(2,18),
                          .5-1./np.unique(fit.rules[fit.rules[:,2]==12,3]),np.linspace(.48,.5,22)])
    z=fit.grid(k,extra,3500)
    y=fit.refine(z,85,.0004)
    v=fit.linear(y[:,:3])
    np.savez("a/g%d"%k,x=y[:,:3],v=v)
PY
EARLY=1 python -B heal.py a/i12.npz a/cells a/j a/g*.npz
python -B cert.py a/j6.npz a/candidate
python -B solve.py a/j6.npz -s 7070 -p b/k -t .24 -n 36 -r 128 -l 390
python -B solve.py b/k35.npz -s 7092 -p d/b -n 34 -k 12 -l 390 -r 127 -t .66
python -B solve.py d/b33.npz -s 7092 -p a2/w -n 16 -k 12 -l 390 -r 150 -t .14 -m -1.1
python -B cert.py a2/w15.npz a2/try
KISSING_THREADS=8 ./debug --neighbors <a2/try 2>a2/cells
python -B heal.py a2/w15.npz a2/cells a2/v
python -B cert.py a2/v9.npz a2/candidate
echo "These two candidates need exact checks. The diagnostic runs skip cells."
