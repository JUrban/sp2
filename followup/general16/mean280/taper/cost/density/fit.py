import addon
import os, time, numpy as np

os.environ.update(
    POWER="6", C0="540", EDGE=".02", TE="2.8e-5", RE="1.6e-7", SE="2.5e-6", REF="1", EIG="1.1e-8"
)
a = np.load("fit.npz")
os.environ["NECK"] = str(a["neck"])
from weightcap import WithCap

os.environ["EPS"] = str(a["eps"])
spec = ",".join(
    ":".join(str(a[f"cap{i}_{k}"]) for k in ("j", "m", "ell", "f")) for i in range(int(a["count"]))
)


def go(tag, zz):
    st = time.time()
    m = WithCap(float(a["T"]), len(a["z"]) - 1, len(a["aux"]), int(a["p"]), int(a["h"]), spec)
    h, price = np.array(zz).T

    def F(Y):
        u = Y[:, None] * (4 * m.T)
        return np.maximum(0.0, 1.0 - u / h)

    m.func = F
    m.price = price
    y, q = addon.choose(m.T)
    from general import chain

    x = [chain(np.vstack([a["x0"], q])), a["x1"]]
    g = x, np.unique(np.r_[a["Y"], y]), a["X"]
    v = m.solve(g)
    print(tag, v, round(time.time() - st, 2), m.pi.value, m.nu.value, len(g[0][0]), flush=True)


import sys

for tag in sys.argv[1:]:
    K, q, fee, c, m = map(float, tag.split(","))
    addon.activate([[h, q, K, fee, c, N, m] for h, N in addon.ids])
    go(tag, addon.ids)
