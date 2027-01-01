#!/usr/bin/env bash
# Rebuild the common spectrum and check orbit coverage independently of
# any prior label files. Use at most OMP_NUM_THREADS worker threads.
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"
cp "$src"/{basis,nine.py,support.cpp,orbits.cpp} .
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-12}
compiler=${CXX:-g++}
"$compiler" -std=c++20 -Wall -Wextra -O3 -fopenmp support.cpp -o support
./support | tee support.log
diff -u "$src/support.log" support.log
sed -e 's/P = 257/P = 97/' -e 's/roots\[k - 1\] \* 2/roots[k - 1] * 8/' \
    -e 's/roots\[15\] \* 2/roots[15] * 8/' support.cpp > second.cpp
grep -q 'P = 97' second.cpp
"$compiler" -std=c++20 -Wall -Wextra -O3 -fopenmp second.cpp -o second
./second | diff -u "$src/support.log" -
"$compiler" -std=c++20 -O3 orbits.cpp -o orbits
./orbits 9 > nine
python3 -ISB nine.py | tee nine.log
for f in nine.log open9; do diff -u "$src/$f" "$f"; done
