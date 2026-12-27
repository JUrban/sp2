#!/bin/bash
# Repeat the final search step from the retained samples in fit.npz.
set -eu
dest=$(cd "$(dirname "$0")" && pwd)
p=$(cd "$dest"/../../solo16 && pwd)
s=$p/universal/search
v=$(mktemp -d)
echo "Working directory $v"
cp "$s"/{weightcap.py,general.py,global.cc,weight.cc,weightkink.py,blkcvx.py,gpeaks.py} "$v"
cd "$v"
export PYTHONPATH=$p OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -march=native -ffast-math -fPIC -shared global.cc -o global.so
g++ -O3 -march=native -ffast-math -fPIC -shared weight.cc -o weightscan.so
export EPS=.0071 EDGE=.02 TE=2.8e-5 RE=1.6e-7 SE=2.5e-6 REF=1 EIG=1.1e-8
python -B - "$dest/fit.npz" <<'PY'
import sys
import numpy as np
from weightcap import WithCap
m=WithCap(1.61,79,10,8,1,"6:2:4:1.684")
m.testfit()
a=np.load(sys.argv[1])
v=m.solve(([a["x0"],a["x1"]],a["Y"],a["X"]))
print("Objective",v,flush=True)
np.savez("trial",**m.data())
PY
python -B "$s/export.py" trial claim.json
cmp claim.json "$dest/claim.json"
echo "Export reproduced"
