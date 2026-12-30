#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export OMP_NUM_THREADS=${2:-1}
[[ "$OMP_NUM_THREADS" =~ ^([1-9]|1[0-9]|20)$ ]] || exit 2
cert=${1:-fifth}
flags=()
if [[ ${SANITIZE:-0} == 1 ]]; then
    flags=(-fsanitize=undefined -fno-sanitize-recover=all)
fi
"${CXX:-g++}" -std=c++20 -Wall -Wextra -Wshadow -O3 -fopenmp "${flags[@]}" third.cpp -o "$tmp/cover"
python3 -ISB table.py "$cert/certificate.json.xz" "$tmp/input."
if [[ ${DOUBLE:-0} == 1 ]]; then
    python3 -IB second.py "$cert/certificate.json.xz" "$tmp/input."
fi
for k in 0 1 2 3; do
    "$tmp/cover" < "$tmp/input.$k"
done
