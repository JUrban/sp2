#!/bin/bash
# Optional numerical work only. Proofs run from ../record without this step.
set -euo pipefail
source_dir=$(cd "$(dirname "$0")" && pwd)
record=$(cd "$source_dir/../record" && pwd)
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
cp "$source_dir"/*.{py,cc,npz} "$dir"
cd "$dir"
ln -s "$record/kr" kr
unset RANK EARLY
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -std=c++17 -O3 -march=native -ffast-math -fopenmp -fPIC -shared profile.cc -o p.so
python -B - "$record" <<'PY'
from cert import convert
from pathlib import Path
import lzma, os, sys
for bound in (6999,7026,7032,7034,7037,7044,7057,7091,7099):
    os.environ["RANK"] = "1" if bound in (6999,7026,7032,7034,7037,7044,7057) else "0"
    convert(f"f{bound}.npz","test.xz")
    if lzma.open("test.xz").read()!=lzma.open(Path(sys.argv[1])/str(bound)/"neighbors_16.json.xz").read():
        raise ValueError(f"Different parameters at {bound}")
    print("Match after decompression",bound)
PY
if test "${1:-}" = --smoke; then
    python -B kt.py 80
    cp grid.npz grid128.npz
    python -B solve.py -n 1 -t .025
fi
