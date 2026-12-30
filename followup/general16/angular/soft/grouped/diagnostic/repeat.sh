#!/bin/bash
set -eu
here=$(cd "$(dirname "$0")" && pwd)
g=$(cd "$here/../../../.."&&pwd)
p=$(cd "$g"/../solo16 && pwd)
s=$p/universal/search
v=$(mktemp -d)
echo "Working directory $v"
cp "$s"/{weightcap.py,general.py,global.cc,weight.cc,weightkink.py,blkcvx.py,gpeaks.py} "$v"
cd "$v"
patch -p1 < "$g/flat/fit.patch"
cp "$g"/diamond/{expr.py,table.json} .
cp "$g"/flat/fit.npz .
sed -i '/V, D, R = self.dom(Y)/a\        ft=self.func(Y); nu=cp.Variable(ft.shape[1],nonneg=True); self.nu=nu' weightcap.py
sed -i -e '/single = self.gamma/s/$/ - ft @ nu/' -e '/prob = cp.Problem/s/cp.sum(self.z)/cp.sum(self.z)+ self.price @ nu\/N/' weightcap.py
cp "$here"/tryfl.py .
export PYTHONPATH=$p OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -march=native -ffast-math -fPIC -shared global.cc -o global.so
g++ -O3 -march=native -ffast-math -fPIC -shared weight.cc -o weightscan.so
for code in "${@:-1}"; do python -B tryfl.py "$code"; done
