#!/bin/bash
# Repeat the final search step from the retained samples in fit.npz.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
dest=$(cd "${1:-$here}" && pwd)
p=$(cd "$here"/../../solo16 && pwd)
s=$p/universal/search
v=$(mktemp -d)
echo "Working directory $v"
cp "$s"/{weightcap.py,general.py,global.cc,weight.cc,weightkink.py,blkcvx.py,gpeaks.py} "$v"
cd "$v"
patch -p1 < "$here/../obtuse/slopes.patch"
patch -p1 < "$here/../diamond/diamond.patch"
patch -p1 < "$here/rank.patch"
cp "$here"/../diamond/{expr.py,table.json} .
export POWER=6 C0=540
export PYTHONPATH=$p OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -std=c++20 -O3 -march=native -ffast-math -fPIC -shared global.cc -o global.so
g++ -std=c++20 -O3 -march=native -ffast-math -fPIC -shared weight.cc -o weightscan.so
export EDGE=.02 TE=2.8e-5 RE=1.6e-7 SE=2.5e-6 REF=1 EIG=1.1e-8
python -B - "$dest/fit.npz" <<'PY'
import sys, os
import numpy as np
from weightcap import WithCap
a=np.load(sys.argv[1])
os.environ["EPS"]=str(a["eps"])
spec=",".join(":".join(str(a[f"cap{i}_{k}"]) for k in ("j","m","ell","f"))
              for i in range(int(a["count"])))
m=WithCap(float(a["T"]),len(a["z"])-1,len(a["aux"]),int(a["p"]),int(a["h"]),spec)
m.testfit()
v=m.solve(([a["x0"],a["x1"]],a["Y"],a["X"]))
print("Objective",v,flush=True)
np.savez("trial",**m.data())
PY
bash "$here/export.sh" trial claim.json
cmp claim.json "$dest/claim.json"
echo "Export reproduced"
