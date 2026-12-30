#!/bin/bash
# Alternate construction and a full-degree subdivision run.
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cert=${1:-fifth}
export KISSING_THREADS=${2:-1}
[[ "$KISSING_THREADS" =~ ^([1-9]|1[0-9]|20)$ ]] || exit 2
flags=()
if [[ ${SANITIZE:-0} == 1 ]]; then
    flags=(-fsanitize=undefined -fno-sanitize-recover=all)
fi
python3 -IB second.py "$cert/certificate.json.xz" "$tmp/input." --write
python3 -ISB upstream.py "$tmp/check"
read -r _ unit _ _ <"$tmp/input.0"
[[ "$unit" =~ ^[0-9]+$ ]]
"${CXX:-g++}" -std=c++20 -O3 -pthread -DANGLE_UNIT="$unit" "${flags[@]}" "$tmp/check/triple.cpp" -o "$tmp/cover"
for k in 0 1 2 3; do
    "$tmp/cover" < "$tmp/input.$k"
done
