#!/usr/bin/env bash
# Run in the directory containing this script. No external graph software.
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=${THREADS:-4}
test "$OMP_NUM_THREADS" -ge 1 && test "$OMP_NUM_THREADS" -le 20 || exit 1
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
flags=(-std=c++20 -O3 -march=native -fopenmp)
if [[ ${CHECK:-0} == 1 ]]; then
    flags+=(-D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
fi
for name in outer audit; do
    g++ "${flags[@]}" "$name.cpp" -o "$scratch/$name"
    "$scratch/$name" | sort -n -k1,1 | diff -u "$name.log" -
    echo "$name OK"
done
cd blocks
for name in orbits block audit11; do
    g++ "${flags[@]}" "$name.cpp" -o "$scratch/$name"
done
python3 -ISB basis.py > "$scratch/placements"
"$scratch/orbits" > "$scratch/bases" 2> "$scratch/counts"
checkcases() {
    local k=$1 output=$2 rc=0
    "$scratch/block" "$scratch/placements" "$scratch/bases" "$k" > "$scratch/out" 2>> "$output" || rc=$?
    if [[ $k == 11 ]]; then
        test "$rc" = 0
        test ! -s "$scratch/out"
    else
        test "$rc" = 2
        xz -dc "left$k.xz" > "$scratch/expected"
        sort -n -k1,1 -k2,2 -k3 "$scratch/out" | diff -u "$scratch/expected" - | head -40
    fi
}
checkcases 11 "$scratch/counts"
checkcases 12 "$scratch/counts"
diff -u counts.log "$scratch/counts"
python3 -ISB analyze_cases.py 12 left12.xz | diff -u classes12.log -
python3 -SB shortcheck.py
"$scratch/audit11" | diff -u audit11.log -
echo "11 and 12 OK"
if [[ ${LONG:-0} == 1 ]]; then
    checkcases 13 "$scratch/long"
    python3 -ISB analyze_cases.py 13 left13.xz >> "$scratch/long"
    diff -u thirteen.log "$scratch/long"
    echo "13 OK"
fi
