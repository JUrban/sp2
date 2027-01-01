#!/usr/bin/env bash
# Run in a temporary directory, including the optional alternate prime.
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp eight eight.py basis rank.cpp "$work/"
cd "$work"
python3 -ISB eight.py | tee eight.log
for f in eight.log open8 jobs; do diff -u "$src/$f" "$f"; done
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-12}
check() {
    "${CXX:-g++}" -std=c++20 -Wall -Wextra -O3 -fopenmp "$1" -o rank
    ./rank | tee output
    diff -u "$src/rank.log" output
}
check rank.cpp
if [[ ${1:-} == alternate ]]; then
    sed -e 's/P = 257/P = 97/' -e 's/roots\[k - 1\] \* 2/roots[k - 1] * 8/' \
        -e 's/roots\[15\] \* 2/roots[15] * 8/' -e 's/(71 \* i)/(131 * i)/' \
        rank.cpp > alternate.cpp
    grep -q 'P = 97' alternate.cpp
    grep -q '131 \* i' alternate.cpp
    check alternate.cpp
fi
