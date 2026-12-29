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
"${CXX:-g++}" "${flags[@]}" test.cc -o "$dir/test"
"$dir/test" | diff -u test.log -
echo 'Walsh check passed'
python3 -IB direct.py | diff -u direct.log -
echo 'Direct check passed'
bash ../blocks/replay.sh
