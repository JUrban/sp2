#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
w=$(mktemp -d)
trap 'rm -rf "$w"' EXIT
cp ../joint/{basis,rank.cpp} "$w"
python3 -SB periods.py "$w/jobs" | tee "$w/periods.log"
cd "$w"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
check() {
   "${CXX:-g++}" -std=c++20 -Wall -Wextra -Werror -O3 -march=native -fopenmp "$1" -o rank
   ./rank | tee rank.log
   cat periods.log rank.log | diff -u "$src/spectra.log" -
}
check rank.cpp
if [[ ${CHECK:-0} == 1 ]]; then
    sed -e 's/P = 257/P = 97/' -e 's/roots\[k - 1\] \* 2/roots[k - 1] * 8/' \
        -e 's/roots\[15\] \* 2/roots[15] * 8/' -e 's/(71 \* i)/(131 * i)/' \
        rank.cpp > alternate.cpp
    grep -q 'P = 97' alternate.cpp
    grep -q '131 \* i' alternate.cpp
    check alternate.cpp
fi
