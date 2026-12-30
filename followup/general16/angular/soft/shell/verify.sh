#!/usr/bin/env bash
# Exact shell check. Optional third argument "both" for the second reconstruction and full degree.
set -euo pipefail
cd "$(dirname "$0")"
width=${1:-10}
jobs=${2:-1}
if ! [[ "$jobs" =~ ^([1-9]|1[0-9]|20)$ ]]; then exit 1; fi
case "$width" in
    2) target=7032 ;;
    10) target=7162 ;;
    40) target=7671 ;;
    *) echo "Unexpected shell" >&2; exit 1 ;;
esac
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
extra=()
if test "${SANITIZE:-0}" = 1; then
    extra=(-fsanitize=undefined -fno-sanitize-recover=all)
fi
witness=$width/witness.json.xz
python3 -SB input.py "$witness" "$width" --write "$tmp/table" |tee "$tmp/input.log"
diff -u "$width/input.log" "$tmp/input.log"
"${CXX:-g++}" -std=c++20 -Wall -Wextra -Wshadow -O3 -fopenmp "${extra[@]}" cover.cpp -o "$tmp/cover"
OMP_NUM_THREADS=$jobs "$tmp/cover" 2 <"$tmp/table" |tee "$tmp/cover.log"
grep -q "^PASS N=$target rankmode=2 " "$tmp/cover.log"
echo "Verified upper bound $((target-1)) with squared distance at most 4 + $width/1000."
if test "${3:-}" = both; then
    python3 -SB second.py "$witness" "$tmp/table" "$width" |tee "$tmp/second.log"
    diff -u "$width/second.log" "$tmp/second.log"
    python3 -SB upstream.py ../../record "$tmp"
    "${CXX:-g++}" -std=c++20 -O3 -pthread "${extra[@]}" "$tmp/triple.cpp" -o "$tmp/upstream"
    KISSING_THREADS=$jobs KISSING_FULL_DEGREE=1 "$tmp/upstream" --neighbors <"$tmp/table" |tee "$tmp/full.log"
    grep -q '^PASS ' "$tmp/full.log"
fi
