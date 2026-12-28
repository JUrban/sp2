"""Round one numerical proposal to integers. The proof uses check.py instead."""

import json, sys
import numpy as np
from pathlib import Path

w = np.load(sys.argv[1])
l, a, k, p, d, s, e, delta = w["base"]
a, k, p, d = map(int, (a, k, p, d))
assert l in (8 / 15, 0.5) and a <= p and s == 16 and e == 4 and delta == 0.55
scale = 10**17


def row(r):
    return [int(round(float(t) * scale)) for t in r]


G = []
for j in range(p + 1):
    M = w[f"M{j}"]
    F = np.array([float(w["center"])] + [np.sqrt(w["scale"][j])] * k)
    if j > a:
        M = np.pad(M, ((1, 0), (1, 0)))
    M = (M + M.T) * 0.5 * np.outer(F, F)
    if j > a:
        M[0, 0] = 1.0e-6
    G.append([row(r) for r in M])
result = dict(
    level="8/15" if l == 8 / 15 else "1/2",
    k=k,
    p=p,
    d=d,
    scale=scale,
    b=row([w["b"] + 0.00005])[0],
    exception=row([w["H"] + 0.02])[0],
    z=row(w["z"]),
    axial=row(w["Z"]),
    G=G,
)
Path(sys.argv[2]).write_text(json.dumps(result, indent=2) + "\n")
