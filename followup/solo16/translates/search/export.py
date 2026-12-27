"""Export three-layer results to integer data at 14 decimal places."""

from pathlib import Path
import numpy as np
from fractions import Fraction as Q
import json, sys, os


def export(src, dest, adjust=2.0e-11):
    v = np.load(src + ".npz")
    unit = 10**14

    def rnd(x):
        if np.ndim(x) == 0:
            return round(float(x) * unit)
        return list(map(rnd, x))

    k = len(v["aux"][0])
    A, B, C = [v["G%d" % i].reshape(-1, k, k) for i in range(3)]
    G = []
    fix = 0
    for i, M in enumerate(C):
        if i % 2 == 0:
            j = i // 2
            M = np.block([[A[j], B[j]], [B[j].T, M]])
            if i == 0:
                x = v["aux"].reshape(1, -1)
                M = np.block([[v["head"].reshape(1, 1), x], [x.T, M]])
        M = (M + M.T) * 0.5
        a, U = np.linalg.eigh(M)
        shift = (U * np.maximum(0.0, adjust - a)) @ U.T
        fix += np.linalg.norm(shift, ord=2) * k
        G.append(rnd(M + (shift + shift.T) * 0.5))
    z = rnd(v["z"])
    total = sum(sum(row[::2]) - sum(row[1::2]) for row in z)
    ratio = Q(512, 40320 * total) * (sum(z[0]) + Q(G[0][0][0], 131070))
    claim = "0.%015d" % (int(ratio * 10**15) + 1)
    print("Claim", claim, "PSD adjustment", fix)
    data = dict(
        beta=str(Q(str(v["beta"]))),
        cut=str(Q(str(v["beta"])) + int(round(float(v["cut"] - v["beta"])))),
        z=z,
        G=G,
        nf=int(v["nf"]),
        unit=unit,
        claim=claim,
    )
    Path(dest).write_text(json.dumps(data, indent=1) + "\n")


if __name__ == "__main__":
    export(sys.argv[1], sys.argv[2])
