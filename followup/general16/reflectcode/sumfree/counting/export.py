"""Convert an exploratory search output to integer coefficients."""

import json, sys, numpy as np
from pathlib import Path

src, dst = sys.argv[1:3]
a = np.load(src, allow_pickle=False)
k, K, p, d, ex, ey, l, h, c, dx, dy = a["base"]
k, K, p, d = map(int, (k, K, p, d))
assert [ex, ey, l, h, c, dx, dy] == [8, 4, 0.25, 1.5, 20, 0.5, 0.8]
SC = 10**16


def rnd(y):
    return round(float(y) * SC) if y.ndim == 0 else [rnd(t) for t in y]


G = [x.copy() for x in a["G"]]
G[0] = np.block([[a["g"][None, None], a["C"][None, :]], [a["C"][:, None], G[0]]])
v = dict(
    price=rnd(a["total"] if "total" in a else a["allow"]),
    low=(rnd(a["allow"]) if "total" in a else 0),
    scale=SC,
    k=k,
    m=K,
    p=p,
    d=d,
    z=rnd(a["z"]),
    G=[rnd((x + x.T) / 2) for x in G],
)
Path(dst).write_text(json.dumps(v, indent=1) + "\n")
print(float(a["val"]))
