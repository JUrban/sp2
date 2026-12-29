#!/bin/bash
# Approximate replay from the saved 7070 checkpoint. Numerical outcomes will vary.
set -euo pipefail
source_dir=$(cd "$(dirname "$0")" && pwd)
record=$(cd "$source_dir/../record" && pwd)
dir=$(mktemp -d)
echo "Numerical files will be kept in $dir"
cp "$source_dir"/*.{py,cc,npz} "$dir"
cd "$dir"
ln -s "$record/kr" kr
unset EARLY
export RANK=1 OMP_NUM_THREADS=9 OPENBLAS_NUM_THREADS=5 MKL_NUM_THREADS=1
g++ -std=c++17 -O3 -march=native -ffast-math -fopenmp -fPIC -shared profile.cc -o p.so
g++ -std=c++20 -O3 -fopenmp "$record/cover.cpp" -o cover
mkdir m n q
python -B solve.py --resume start7070.npz -s 7070 -p m/s -t 1.48 -r 127 -l 493 -k 13 -u .71 -n 112 -m -3.76
python -B solve.py --resume m/s111.npz -s 7055 -p n/s -t 1.05 -r 125 -l 492 -k 13 -u .71 -n 215 -m 2.15
python -B solve.py n/s214.npz -s 7058 -p q/k -t .184 -r 165 -l 474 -k 13 -u .91 -n 25 -m -1.36
python -B cert.py q/k24.npz q/a
# A diagnostic run always exits with status 1. Require its report.
if SHOW_CELLS=1 ./cover 1 <q/a >q/debug 2>q/cells; then exit 1;fi
grep '^DIAGNOSTIC N=7058 ' q/debug
if [ -s q/cells ]; then
    python -B heal.py q/k24.npz q/cells q/u
    python -B cert.py q/u9.npz q/b
else
    cp q/a q/b
fi
echo "Trial verification. Use the proof replay with an independently reconstructed input."
./cover 1 <q/b
