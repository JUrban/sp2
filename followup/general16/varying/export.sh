#!/bin/bash
set -eu
here=$(cd "$(dirname "$0")" && pwd)
python -B "$here"/../../solo16/universal/search/export.py "$1" "$2"
python -B - "$1.npz" "$2" <<'PY'
from pathlib import Path
import numpy as np, json,sys
a=np.load(sys.argv[1])
p=Path(sys.argv[2])
x=json.loads(p.read_bytes())
x.update(shares="adaptive",neck=round(float(a["neck"])*10**6))
p.write_text(json.dumps(x,sort_keys=True,separators=(",",":"))+"\n")
PY
