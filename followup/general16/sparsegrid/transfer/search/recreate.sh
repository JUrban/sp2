#!/bin/bash
# Approximate experiment only. Run in an empty directory.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 MKL_NUM_THREADS=1
src=$(cd "$(dirname "$0")" && pwd)
export PYTHONPATH=$src
mkdir duplex
python -Bc 'import shell; shell.make()'
python -B "$src/group.py"
for side in 0 1;do
    python -B "$src/orbit.py" "$side"
    python -B "$src/orbit.py" "$side" all
done
python -B "$src/index.py"
for side in 0 1;do
    if [ "$side" = 0 ];then
        ids=(0 1 4 5 7 11 14 13 9)
    else
        ids=(7 0 17 9 14 4 6 5 21 11 1 13 19 16)
    fi
    python -B "$src/calc.py" "$side"
    for pass in calc block extract;do
        python -B "$src/$pass.py" "$side" "${ids[@]}"
    done
    python -B "$src/extract.py" "$side"
done
M=1 N=496 OUT=first python -B "$src/model.py"
M=4 N=449 NOFIVE=1 ONLY=1 OUT=basis python -B "$src/model.py"
