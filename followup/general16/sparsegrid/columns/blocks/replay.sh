#!/bin/bash
set -euo pipefail
export LC_ALL=C OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$(dirname "$0")"
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
flags=(-std=c++20 -Wall -Wextra -march=native -O3)
if test "${SANITIZE:-0}" = 1; then
    flags+=(-fsanitize=undefined -fno-sanitize-recover=all -D_GLIBCXX_ASSERTIONS)
fi
# Only the first assertion of the signed-axis paper is used.
(
    cd ../../halves/axis
    "${CXX:-g++}" "${flags[@]}" check.cpp -o "$dir/axis"
    "$dir/axis" | diff -u check.log -
)
echo 'Axis bound passed'
python3 -ISB small.py | diff -u small.log -
echo 'Small block matrix passed'
python3 -SB any.py | diff -u any.log -
echo 'General mixture matrices passed'
python3 -IB caps.py | diff -u caps.log -
echo 'Projection caps passed'
"${CXX:-g++}" "${flags[@]}" blocks.cpp -o "$dir/blocks"
xz -dc prices.xz | "$dir/blocks" | diff -u check.log -
echo 'Enumeration and certificates passed'
if test "${AUDIT:-0}" = 1; then
    python3 -B audit.py | diff -u audit.log -
    echo 'Price cross-check passed'
fi
