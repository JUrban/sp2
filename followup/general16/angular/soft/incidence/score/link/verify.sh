#!/usr/bin/env bash
# Exact recalculation of the common-contact balances.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
g++ -std=c++17 -O3 -march=native -Wall -Wextra -o "$work/orbits" orbits.cpp
"$work/orbits" | diff -u orbits.txt -
python -ISB integer.py | diff -u integer.log -
python -ISB mixed.py | diff -u mixed.log -
python -ISB matching.py | diff -u matching.log -
python -IB balance.py "${1:-1}" | diff -u balance.log -
echo 'All checks matched'
