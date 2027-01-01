#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
w=$(mktemp -d)
trap 'rm -rf "$w"' EXIT
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
if [[ ${CHECK:-0} == 1 ]]; then
    flags=(-O2 -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
else
    flags=(-O3 -march=native)
fi
g++ -std=c++20 -Wall -Wextra -Werror -fopenmp "${flags[@]}" join.cpp -o "$w/join"
python3 -SB cases.py >"$w/in"
"$w/join" <"$w/in" >"$w/out"
python3 -SB finish.py "$w/in" "$w/out" | diff -u finish.log -
echo 'Eight-label edge replay passed.'
