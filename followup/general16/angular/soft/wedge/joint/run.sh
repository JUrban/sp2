#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
compiler=("${CXX:-g++}")
"${compiler[@]}" -Wall -std=c++20 -O3 box.cpp -o "$tmp/cover"
for file in "$@"
do
    sha256sum "$file"
    for j in 0 1 2 3 4 5
    do
        python -IB polar.py "$file" "$j" "$tmp/p$j" | sed "s,$tmp/,,"
        "$tmp/cover" <"$tmp/p$j"
    done
done
