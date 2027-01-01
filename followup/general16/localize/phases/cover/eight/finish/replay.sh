#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
flags=(-std=c++20 -Wall -Wextra -O3)
if [[ ${SANITIZE:-0} == 1 ]]; then
    flags+=(-O1 -fsanitize=undefined,bounds -fno-sanitize-recover=all)
fi
g++ "${flags[@]}" scan.cpp -o "$work/scan"
"$work/scan" > "$work/residual" 2> "$work/scan.log" || { cat "$work/scan.log"; exit 1; }
diff -u scan.log "$work/scan.log"
python3 -ISB windows.py "$work/residual" | tee "$work/output"
diff -u windows.log "$work/output"
