import sys
import numpy as np
from model import *

for f in sys.argv[1:]:
    a = np.load(f)
    M = Model(a["B"], int(a["D"]))
    z = a["t"]
    T = a["T"]
    g = ~np.isin(z, bw)
    n = g.sum()
    V = a["x"]
    print(
        f.split("/")[-1],
        "gap",
        V[-2] if M.closed else M.pairs(np.array([-4])) @ V,
        "c2",
        M.multiplier(z)[-1] @ V,
    )
    if "dual" in a:
        wg = a["dual"][:n]
        print(
            "pair", [(round(float(t), 4), round(float(w), 2)) for t, w in zip(z[g], wg) if w > 0.01]
        )
        y = T[~supported(T)]
        h = (y[:, 1] == 2) & (y[:, 2] == 2)
        D = {t: q for (t, _, _), q in zip(y[h], a["dual"][n : n + len(y)][h] / 3)}
        print(
            "tau",
            [
                (round(float(t), 4), round(float(D[t] / w), 2))
                for t, w in zip(z[g], wg)
                if 0 < t < 1 and w > 0.01
            ],
        )
