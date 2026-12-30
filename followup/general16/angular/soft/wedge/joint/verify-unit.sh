#!/usr/bin/env bash
# The two expansion programs are independent. Both runs use unit.cpp for the cover.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
sha256sum z534.txt
python -IB unit.py z534.txt "$tmp/direct" | sed "s,$tmp/,,"
python -IB samples.py z534.txt 0 "$tmp/values"
cmp "$tmp/direct" "$tmp/values"
flags=(-Wall -std=c++20 -O3)
if [[ ${SANITIZE:-0} == 1 ]]; then
    flags+=(-fsanitize=undefined -fno-sanitize-recover=all)
fi
"${CXX:-g++}" "${flags[@]}" unit.cpp -o "$tmp/cover"
"$tmp/cover" <"$tmp/direct"
"$tmp/cover" rotate <"$tmp/values"
