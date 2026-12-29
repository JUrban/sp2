#!/bin/bash
# Self-contained check using the second reader and second subdivision algorithm.
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
bound=${1:-6999}
case "$bound" in
  6999) mode=2 ;;
  7026|7032|7034|7037|7044|7057) mode=1 ;;
  7091|7099) mode=0 ;;
  *) echo "Unexpected bound" >&2; exit 1 ;;
esac
export OMP_NUM_THREADS=${2:-1}
if ! [[ "$OMP_NUM_THREADS" =~ ^([1-9]|1[0-9]|20)$ ]]; then exit 1; fi
extra=()
if test "${SANITIZE:-0}" = 1; then
    extra=(-fsanitize=undefined -fno-sanitize-recover=all)
fi
"${CXX:-g++}" -std=c++20 -Wall -Wextra -Wshadow -O3 -fopenmp "${extra[@]}" cover.cpp -o "$tmp/cover"
python3 -SBu independent.py "$bound/neighbors_16.json.xz" --write "$tmp/input"
"$tmp/cover" "$mode" <"$tmp/input" | tee "$tmp/status"
grep -q "^PASS N=$((bound+1)) rankmode=$mode " "$tmp/status"
echo "Verified upper bound $bound for dimension 16"
