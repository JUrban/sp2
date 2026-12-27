"""Export Gaussian test vectors in the integer normalization of the proof."""

import numpy as np
import sys, json
from pathlib import Path

src, dst = sys.argv[1:]
x = np.load(src)
data = {k: int(x[k]) for k in ("s", "k", "a", "roots") if k != "roots" or x[k]}
data.update({key: [round(i * 10**13) for i in x[key]] for key in ("z", "w")})
Path(dst).write_text(json.dumps(data, indent=1))
