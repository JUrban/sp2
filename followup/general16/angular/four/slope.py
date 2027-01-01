"""Sensitivity of the pair-indexed tests with fixed valid tetrahedra."""

from blocks import Array
from search import Test
from extra import frames, apply
from zonal import coefficients
import numpy as np
from copy import copy
from collections import defaultdict
import sys
from pathlib import Path


def terms(r, dual):
    # Combine into a monomial basis before evaluation.
    c = defaultdict(lambda: np.zeros((r.m, r.m)))
    for key, Z in dual.items():
        if key[0] != "global":
            continue
        _, p, q = key
        powers, A = coefficients(p, q)
        L = A.shape[1]
        m = r.m
        Y = Z.reshape(m, L, m, L)
        F = np.einsum("iab,jakb->ijk", A, Y, optimize=True)
        for t, h in zip(powers, F):
            c[tuple(t)] += h
    return np.array(list(c.keys())), np.array(list(c.values()))


def derivative(r, N, colw, dual):
    power, mat = terms(r, dual)
    i, j, col, w, X = frames(r, N)
    maxd = int(np.max(power))
    vals = np.ones((4, maxd + 1, len(i)))
    for k in range(1, maxd + 1):
        vals[:, k] = vals[:, k - 1] * X
    dx = np.zeros_like(X)
    u = np.zeros(len(i))
    for (a, b, c, d), F in zip(power, mat):
        v = F[i, j]
        w1, w2, w3, w4 = [vals[k, s] for k, s in enumerate((a, b, c, d))]
        u += v * w1 * w2 * w3 * w4
        if a:
            dx[0] += v * a * vals[0, a - 1] * w2 * w3 * w4
        if b:
            dx[1] += v * b * w1 * vals[1, b - 1] * w3 * w4
        if c:
            dx[2] += v * c * w1 * w2 * vals[2, c - 1] * w4
        if d:
            dx[3] += v * d * w1 * w2 * w3 * vals[3, d - 1]
    dN = np.where(col < r.m, 0.0, np.where(col < r.m + r.kt, 2 / 3, (2 * N - 5) / 6))
    dn = np.dot(dN * u, colw[col])
    t = copy(r)
    dv = []
    for h in range(r.m):
        t.t = r.t.astype(complex)
        t.t[h] += 1.0e-24j
        delta = np.imag(frames(t, N)[-1]) / 1.0e-24
        dv.append(np.dot(w * colw[col], np.sum(dx * delta, axis=0)))
    return np.array(dv), dn


def inspect(name, D):
    z = np.load(name)
    N = int(z["N"])
    t = z["t"]
    a = Test(Array(t), N)
    h = int(Path(name).stem.split(":")[1])
    if h >= 0:
        a.anchored(h)
    apply(a, str(D))
    a.q = z["q"]
    a.x = z["x"][:-1]
    from vary import derivatives

    d, dn = derivatives(a, z["z"])
    price = z["x"][-1]
    print(Path(name).stem, price, dn, N - price / dn, (d / dn).round(2).tolist(), flush=True)


if __name__ == "__main__":
    for f in sys.argv[2:]:
        inspect(f, int(sys.argv[1]))
