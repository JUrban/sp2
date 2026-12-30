#!/usr/bin/env bash
# Input is the name of the sampled result, omitting .npz.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
bash "$here"/../flat/export.sh "$1" "$2"
python -B - "$1.npz" "$2" <<'PY'
from fractions import Fraction as Q
import numpy as np
from pathlib import Path
import sys,json
src,dst=map(Path,sys.argv[1:])
a=np.load(src)
d=json.loads(dst.read_bytes())
d.pop("diamond", None)
lam=[round(Q(float(x))*d['unit']) for x in a['nu']]
d['taper_counts']=lam
z=d["z"]
rhs=sum(p*k for p,k in zip(lam,[7040,7045,7070],strict=True))
ratio=(Q(d['sigma'])/8)**8*(sum(z)+Q(2*rhs+d['G'][0][0][0],131070))/(40320*(sum(z[::2])-sum(z[1::2])))
d['claim']="0.%015d"%(int(ratio*10**15)+1)
print("Including payments",d['claim'],ratio)
dst.write_text(json.dumps(d,sort_keys=True,separators=(',',':'))+'\n')
PY
