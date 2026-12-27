from pathlib import Path
import numpy as np
from fractions import Fraction as F
import sys, json


def export(fs, dest, taper, tau=0.29, tail=2, p=6, pad=1.0e-6, PSD=True):
    v = np.load(fs + ".npz")
    scale = 10**14

    def rnd(a):
        if np.ndim(a) == 0:
            return round(float(a) * scale)
        return list(map(rnd, a))

    z = rnd(v["z"])
    b = rnd(v["b"])
    k = len(v["aux"])
    G = []
    fix = 0
    for i, D in enumerate(v["G"].reshape((-1, k, k))):
        M = (D + D.T) / 2
        if i == 0:
            A = np.zeros((k + 1, k + 1))
            A[0, 0] = v["G0"]
            A[0, 1:] = A[1:, 0] = v["aux"]
            A[1:, 1:] = M
            M = A
        vals, V = np.linalg.eigh(M)
        if PSD and vals[0] < 2.0e-12:
            W = (V * np.maximum(2.0e-12 - vals, 0.0)) @ V.T
            fix += np.linalg.norm(W, ord=2) * k / 2
            M += (W + W.T) * 0.5
        G.append(rnd((M + M.T) * 0.5))
    b[0] += rnd(fix + pad)
    ratio = (
        F(256, 40320)
        * (sum(z) + b[0] + F(G[0][0][0], 131070))
        / sum(z[::2] + [-i for i in z[1::2]])
    )
    data = dict(
        z=z,
        G=G,
        b=b,
        tau=str(F(str(tau))),
        tail=tail,
        taper=taper,
        scale=scale,
        claim="%.15f" % (float(ratio) + 5.0001e-16),
    )
    print(fs, float(v["val"]), data["claim"], fix)
    Path(dest).write_text(json.dumps(data, indent=1) + "\n")
    return data


if __name__ == "__main__":
    export(sys.argv[1], sys.argv[2], int(sys.argv[3]), *map(float, sys.argv[4:5]))
