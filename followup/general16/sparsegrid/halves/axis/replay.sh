#!/bin/bash
# Verify both signed-axis claims and the new projected certificate.
set -euo pipefail
export LC_ALL=C
cd "$(dirname "$0")"
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
flags=(-std=c++20 -O3 -march=native -Wall -Wextra)
if [ "${SANITIZE:-0}" = "1" ]; then
  flags+=(-D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
fi
for name in charge check; do
  "${CXX:-g++}" "${flags[@]}" "$name.cpp" -o "$d/$name"
  "$d/$name" |diff -u "$name.log" -
  echo "$name passed"
done
"${CXX:-g++}" "${flags[@]}" -DAXIS ../one/check.cpp -o "$d/project"
xz -dc witness.xz | (cd ../one && "$d/project") |diff -u proj.log -
echo "Projected test passed"
python3 -ISB counter.py |diff -u counter.log -
echo "Counterexamples checked"
