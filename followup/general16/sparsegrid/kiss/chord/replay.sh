#!/bin/bash
# Run by absolute path in a fresh scratch directory.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
src=$(cd "$(dirname "$0")" && pwd)
export PYTHONPATH=$src:$src/..
python -Bu "$src/g.py"
python -Bu "$src/act.py"
sed -e 's/^from large import .*/import numpy as np/' -e 's/in range(3)/in range(4)/g' "$src/../search/modes.py" > modes.py
export PYTHONPATH=$PWD:$PYTHONPATH
python -Bu modes.py
python -Bu "$src/theta.py"
