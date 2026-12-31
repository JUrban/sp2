#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
args=(fail.json full.json)
for k in directional extra cyclic; do
    suffix=$k
    if [[ $k == extra ]];then suffix=ramps;fi
    if [[ $k == directional ]];then suffix=direction;fi
    python3 -ISB "$k.py" "${args[@]}" | diff -u "$suffix.log" -
    echo "$k OK"
done
for file in "${args[@]}";do
    python3 -ISB ../integer.py "$file"
done | diff -u integer.log -
echo "integer OK"
python3 -B ../integral.py "${args[@]}" | diff -u integral.log -
echo "integral OK"
