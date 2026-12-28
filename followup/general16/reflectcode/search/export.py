"""Round a search iterate. The verifier checks the rounded integers."""

from pathlib import Path
import numpy as np
from fractions import Fraction as Q
import json, sys


def export(src, dst):
    v = np.load(src)
    k, p, d, s, e, delta = v["base"]
    k, p, d, e = map(int, (k, p, d, e))
    assert s == 16 and e == 4 and delta == 0.55
    L, B, C, eta = v["collision"]
    scale = 10**14

    def rnd(a):
        if np.ndim(a) == 0:
            return round(float(a) * scale)
        return list(map(rnd, a))

    def sym(M):
        return rnd((M + M.T) * 0.5)

    G = []
    for i, m in enumerate(v["G"].reshape((p + 1, 2 * k, 2 * k))):
        if i == 0:
            w = np.empty((2 * k + 1, 2 * k + 1))
            w[0, 0] = v["G0"]
            w[1:, 0] = w[0, 1:] = v["aux"]
            w[1:, 1:] = m
            m = w
        G.append(sym(m))
    Z = list(map(sym, v["Z"]))
    doc = dict(
        k=k,
        p=p,
        d=d,
        scale=scale,
        q=str(Q(3 - L).limit_denominator(10000)),
        B=str(Q(B).limit_denominator(10000)),
        cap=int(C),
        eta=rnd(eta),
        G=G,
        W=Z,
        b=rnd(v["b"]),
        z=rnd(v["z"].T),
    )
    Path(dst).write_text(json.dumps(doc, indent=1) + "\n")
    print("Estimate", float(v["val"]), flush=True)


if __name__ == "__main__":
    export(*sys.argv[1:])
