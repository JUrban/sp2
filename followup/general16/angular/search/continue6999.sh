#!/bin/bash
# Approximate replay from the saved checkpoint for the 6999 search. Numerical outcomes will vary.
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
python -B solve.py start6999.npz -s 7000 -p r/k -t .186 -r 165 -l 550 -k 13 -u .91 -n 33 -m -1.26
prior=()
fit=r/k30.npz
for phase in u; do
    python -B cert.py "$fit" r/test
    path="r/$phase.cells"
    if SHOW_CELLS=1 ./cover 2 <r/test >r/debug 2>"$path"; then exit 1;fi
    grep '^DIAGNOSTIC N=7000 ' r/debug
    if [ ! -s "$path" ]; then break; fi
    python -B heal.py "$fit" "$path" "r/$phase" "${prior[@]}"
    prior+=("$path.npy")
    fit="r/${phase}9.npz"
done
python -B cert.py "$fit" r/out
echo "Trial verification. Use the proof replay with an independently reconstructed input."
./cover 2 <r/out
