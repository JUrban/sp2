#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
w=$(mktemp -d)
trap 'rm -rf "$w"' EXIT
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-5}
flags=(-std=c++20 -Wall -Wextra -Werror -fopenmp)
if [[ ${CHECK:-0} == 1 ]]; then
    flags+=(-O2 -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
else
    flags+=(-O3 -march=native)
fi
"${CXX:-g++}" "${flags[@]}" pairs.cpp -o "$w/pairs"
"$w/pairs" > "$w/primary"
python3 -ISB verify.py "$w/primary" | tee "$w/check.log"
diff -u check.log "$w/check.log"
if [[ ${SECOND:-0} == 1 ]]; then
    cp ../../../localize/phases/cover/rigid/joint/basis "$w"
    "${CXX:-g++}" "${flags[@]}" ball.cpp -o "$w/ball"
    cd "$w"
    ./ball 0 80 secondary 140
    python3 -ISB "$src/verify.py" secondary | diff -u "$src/check.log" -
    echo 'Second set of orbit counts passed.'
fi
