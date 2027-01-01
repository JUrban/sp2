#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
cd "$(dirname "$0")"
work=$(mktemp -d "${TMPDIR:-/tmp}/d16-rotated.XXXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
cxx=${CXX:-g++}
"$cxx" -std=c++20 -Wall -Wextra -O3 conflict.cpp -o "$work/count"
"$cxx" -std=c++20 -Wall -Wextra -O3 paths.cpp -o "$work/paths"
"$work/count" | diff -u conflict.log -
python3 -ISB orbits.py >"$work/orbits"
diff -u orbits.log "$work/orbits"
"$work/paths" <"$work/orbits" | diff -u paths.log -
echo 'PASS all normalized shifts and all short path counts'
