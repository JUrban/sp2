"""Numerical diagnostics for pair-indexed moments and suspect degrees."""

import numpy as np
from blocks import Array
from extra import frames
from zonal import kernels
import sys


def compare(name, top):
    d = np.load(name)
    N = int(d["N"])
    r = Array(d["t"])
    q = np.maximum(d["q"], 0.0)
    assert np.array_equal(d["rep"], r.rep)
    p, t = r.marginal(q)
    x = np.r_[p, t, q]
    i, j, col, w, X = frames(r, N)
    masses = x[col] * w
    F = {}
    for a, b, K in kernels(X, top):
        s = K.shape[1]
        m = r.m * s
        r0 = r.m
        A = np.zeros((r0, r0, s, s))
        np.add.at(A, (i, j), masses[:, None, None] * K)
        U = A.transpose(0, 2, 1, 3).reshape((m, m))
        U = (U + U.T) / 2
        scale = 1 / np.repeat(np.sqrt(p), s)
        eigen = np.linalg.eigvalsh(U * scale[:, None] * scale[None, :])
        u = eigen[0]
        if u < -0.00001:
            print("negative", a, b, round(u, 7), sum(eigen < 0), round(eigen[-1], 5), flush=True)
        F[a + b, b] = u
    print(
        name,
        N,
        "minima by degree",
        [
            (a, round(min(y for (i, b), y in F.items() if i == a), 6).item())
            for a in range(1, int(top) + 1)
        ],
        flush=True,
    )


if __name__ == "__main__":
    for f in sys.argv[2:]:
        compare(f, sys.argv[1])
