"""Round a search iterate for a finite group or for all larger groups."""

import sys, json, numpy as np
from pathlib import Path

src, dst = sys.argv[1:]
x = np.load(src)
k, p, d, s, e, delta, h, a, b, _ = x["base"]
k, p, d, h = map(int, (k, p, d, h))
assert s == 16 and e == 4 and delta == 0.55 and a == 0.5 and b == 0.1 and h in (8, 16)
assert x["b"].shape == (4,) and not np.any(x["b"])
scale = 10**14


def rnd(y):
    if np.ndim(y) == 0:
        return round(float(y) * scale)
    return list(map(rnd, y))


def sym(m):
    return rnd(0.5 * (m + m.T))


extras = np.array(list(map(sym, x["extra"])), dtype=object).reshape(3, p + 1, k, k).tolist()
data = dict(
    k=k,
    p=p,
    d=d,
    scale=scale,
    h=h,
    z=rnd(x["z"]),
    G=[sym(x[f"M{i}"]) for i in range(p + 1)],
    P=extras[0],
    W=extras[1],
    T=extras[2],
)
Path(dst).write_text(json.dumps(data, indent=1) + "\n")
print(x["val"], x["base"])
