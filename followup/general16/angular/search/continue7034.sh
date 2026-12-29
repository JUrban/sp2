#!/bin/bash
# Approximate replay from the saved checkpoint for the 7034 search. Numerical outcomes will vary.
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
mkdir p r
python -B solve.py start7034.npz -s 7035 -p r/k -t .184 -r 165 -l 474 -k 13 -u .91 -n 25 -m -1.30
prior=()
fit=r/k23.npz
for phase in u v; do
    python -B cert.py "$fit" r/test
    path="r/$phase.cells"
    if SHOW_CELLS=1 ./cover 1 <r/test >r/debug 2>"$path"; then exit 1;fi
    grep '^DIAGNOSTIC N=7035 ' r/debug
    if [ ! -s "$path" ]; then break; fi
    python -B heal.py "$fit" "$path" "r/$phase" "${prior[@]}"
    prior+=("$path.npy")
    fit="r/${phase}9.npz"
done
python -B cert.py "$fit" r/out
echo "Trial verification. Use the proof replay with an independently reconstructed input."
./cover 1 <r/out
