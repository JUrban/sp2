"""Sensitivity of the pair-indexed tests with fixed valid tetrahedra."""

import os
import sys
from collections import defaultdict
from copy import copy
from pathlib import Path

import numpy as np

from blocks import Array
from extra import apply, frames
from search import Test
from zonal import coefficients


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


def lift(r, N, colw, dual):
    """Lift compressed dual variables and differentiate the compression.
    The orientation kernels and coefficients are differentiated separately.
    """
    from total import changes
    from zonal import evaluate

    v = np.zeros(r.m)
    if not any(k[0] == "poly" for k in dual):
        return dual, v
    d = int(os.environ["TOTAL"])
    i, j, col, w, X = frames(r, N)
    wt = w * colw[col]
    full = dict(dual)
    for key, z in dual.items():
        if key[0] != "poly":
            continue
        _, p, q = key
        T = evaluate(X, p, q)
        h = T.shape[1]
        A = np.zeros((r.m, r.m, h, h))
        np.add.at(A, (i, j), wt[:, None, None] * T)
        W = A.transpose(0, 2, 1, 3).reshape((r.m * h, r.m * h))
        W = W + W.T
        for a, (u, du) in enumerate(changes(r.t, p, q, d)):
            if a == 0:
                full["global", p, q] = u @ z @ u.T
                S = W @ u @ z
            v[a] += np.sum(du * S)
    return full, v


def derivative(r, N, colw, dual):
    dual, adj = lift(r, N, colw, dual)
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
    return np.array(dv) + adj, dn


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
