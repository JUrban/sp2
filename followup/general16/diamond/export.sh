#!/bin/bash
set -eu
here=$(cd "$(dirname "$0")" && pwd)
bash "$here"/../obtuse/export.sh "$1" "$2"
python -B - "$1.npz" "$2" <<'PY'
import sys,json,numpy as np
from pathlib import Path
src,dst=map(Path,sys.argv[1:])
claim=json.loads(dst.read_text())
claim["diamond"]=round(10**15*float(np.load(src)["gamma"]))
dst.write_text(json.dumps(claim,sort_keys=True,separators=(",",":"))+"\n")
PY
