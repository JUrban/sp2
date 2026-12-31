#!/usr/bin/env bash
# All inputs are in this tree and ../thick/pair. Run with python-flint 0.9.0.
set -euo pipefail
cd "$(dirname "$0")"
compute_pair_checks() {
  local name
  for name in "$@"; do
    python -B "$name.py" | diff -u "$name.log" -
    printf '%s passed\n' "$name"
  done
}
compute_pair_checks ../thick/pair/check ../thick/pair/counts genuine/pair_value genuine/sensitivity &
a=$!
compute_pair_checks ../thick/pair/audit genuine/spatial_pair &
b=$!
compute_pair_checks genuine/test_inputs &
c=$!
compute_pair_checks genuine/minorant genuine/resquare &
d=$!
compute_pair_checks genuine/deform filtered/other filtered/direct &
e=$!
compute_pair_checks filtered/gauss filtered/shifted filtered/stable &
f=$!
compute_pair_checks filtered/values &
g=$!
status=0
for proc in "$a" "$b" "$c" "$d" "$e" "$f" "$g"; do wait "$proc" || status=1; done
if [[ $status -ne 0 ]]; then exit "$status"; fi
printf 'All Fourier pair comparisons passed.\n'
