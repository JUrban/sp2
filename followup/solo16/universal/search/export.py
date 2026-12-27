"""Round a numerical proposal into exact rational data."""

from pathlib import Path
import numpy as np
from fractions import Fraction as Q
import json, sys, os

top = Path(__file__).resolve().parents[2]


def export(src, dest):
    a = np.load(src + ".npz")
    unit = 10**22

    def rnd(x):
        if np.ndim(x) == 0:
            return round(Q(float(x)) * unit)
        return list(map(rnd, x))

    def rational(x):
        return str(Q(str(x)))

    k = len(a["aux"])
    M = a["G"].reshape(-1, k, k)
    G = []
    for j, m in enumerate(M):
        if j == 0:
            v = a["aux"].reshape(1, -1)
            m = np.block([[a["head"].reshape(1, 1), v], [v.T, m]])
        G.append(rnd((m + m.T) * 0.5))
    z = rnd(a["z"])
    srcs = [w["cap"] for w in json.load(open(top / "rerun2.json"))["caps"]]
    caps = []
    for j in range(int(a["count"])):

        def g(x):
            return a["cap%d_" % j + x]

        C = g("C")
        caps.append(
            dict(
                cap=srcs[int(g("j"))],
                rho=rnd(g("rho")),
                C=rnd((C + C.T) * 0.5),
                W=rnd(g("W")),
                m=int(g("m")),
                f=rational(g("f")),
            )
        )
    T, sigma, eps = [rational(a[k]) for k in ("T", "sigma", "eps")]
    ratio = (
        (Q(sigma) / 8) ** 8
        * (sum(z) + Q(G[0][0][0], 131070))
        / (40320 * (sum(z[::2]) - sum(z[1::2])))
    )
    claim = "0.%015d" % (int(ratio * 10**15) + 1)
    print("Claim", claim, flush=True)
    data = dict(T=T, sigma=sigma, e=eps, h=int(a["h"]), z=z, G=G, caps=caps, unit=unit, claim=claim)
    if "integer_shares" in a and int(a["integer_shares"]) == 1:
        data["shares"] = "integer"
    if "integer_shares" in a and int(a["integer_shares"]) == 2:
        data["shares"] = "weighted"
    Path(dest).write_text(json.dumps(data, separators=(",", ":"), sort_keys=True) + "\n")


if __name__ == "__main__":
    export(*sys.argv[1:3])
