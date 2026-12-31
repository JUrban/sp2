#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
cd "$(dirname "$0")"
tmp=$(mktemp -d)
echo "Results in $tmp"
for task in 'weighted 41.599 12' 'contact -1 14' 'balanced -3 14' 'second -4 14'
do
    set -- $task
    file=new$1.json
    SAVE="$tmp/$file" python -B repair.py 2 1 32 "$3" "$2" 3 0
    if cmp adjusted/"$file" "$tmp/$file";then echo Matched "$file";fi
done
