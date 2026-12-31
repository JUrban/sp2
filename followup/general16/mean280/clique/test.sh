#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
export TOL=2e-8 NOEND=1 SHOW=1
python -B links.py 5,neg,7,n280
OPP=20 python -B links.py 5,neg,7,n280
export N=4321 FIX=0.999768572089794 ORDER=0 OPP=16
python -B links.py 4,a8,7,nmin
SECOND=6 python -B links.py 4,a8,7,nmin
SECOND=4 MODE=both python -B links.py 4,a8,7,nmin
SECOND=4 LIMIT=2 python -B links.py 4,a8,7,nmin
