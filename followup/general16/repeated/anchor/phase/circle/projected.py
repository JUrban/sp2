"""Explore phase costs that use just the first three even root moments."""

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, coo_matrix
from itertools import product


def interp(s, n, anti=False):
    x = (0.5 - s) % 2
    sign = np.sign(1 - x) if anti else 1
    z = n * np.minimum(x, 2 - x)
    if anti:
        return np.maximum(0, 1 - abs(z[..., None] - np.arange(1, n))) * sign[..., None]
    return np.maximum(0, 1 - abs(z[..., None] - np.arange(n + 1)))


def moments(h, n=6, m=10, l=50, projection=True, verbose=False):
    # aggregate bound per root, q=0/1
    z = np.r_[np.linspace(0, np.sqrt(2), l + 1)]
    tt = h * z
    tt = tt[tt <= 1 + 1e-14]
    z = z[: len(tt)]
    p = z[:, None] ** np.arange(0, 7, 2)
    M = np.array([120.0, 30.0, 18.0, 15.0])
    # unknown weights A,B,J,D and moments
    L = 3 * n - 1 + 2 * n + projection * (n + 1)
    c = np.zeros(L)
    c[: n + 1] = 1 / n
    c[0] = c[n] = 1 / (2 * n)
    if projection:
        c[-n - 1 :] = c[: n + 1] * 120 / 256
    c[3 * n - 1 : 4 * n] = c[: n + 1]
    cols = []
    cost = []
    rhs = []

    def add(idx, val, b):
        nonlocal tot
        v = coo_matrix(val)
        cols.append((v.row + tot, idx[v.col], v.data))
        rhs.append(np.broadcast_to(b, (len(val),)))
        tot += len(val)

    tot = 0
    size = L
    eye = np.eye(n + 1)
    mid = eye[:, 1:-1]
    G = np.c_[eye, np.zeros((n + 1, L - n - 1))]
    H = np.c_[np.zeros((n + 1, L - n - 1)), eye] if projection else G * 0
    for a, b in product([1, -1], repeat=2):
        X = G.copy()
        X[:, n + 1 : 2 * n] = a * mid
        X[:, 2 * n : 3 * n - 1] = b * mid
        add(np.arange(L), X, 0)
    if projection:
        add(np.arange(L), H, 0)
    J = np.c_[G[:, : n + 1] * 0, np.zeros((n + 1, 2 * n - 2)), eye, np.zeros((n + 1, L - 4 * n))]
    for b in (-1, 1):
        X = J.copy()
        X[:, 4 * n : 5 * n - 1] = b * mid
        add(np.arange(L), X, 0)
    for q in range(1 + projection):
        for u in np.linspace(0, 0.5, m + 1):
            s = q + u
            v = interp(s + tt, n) + interp(s - tt, n)
            w = interp(s + tt, n, True) - interp(s - tt, n, True)
            f = v @ G + 4 * z[:, None] ** 2 * (v @ J)
            f[:, 4 * n : 5 * n - 1] = 4 * z[:, None] ** 2 * w
            f[:, n + 1 : 2 * n] = w
            f[:, 2 * n : 3 * n - 1] = w * ((-1.0) ** q) / 3
            # no projection equates both signs and sets B=0, J anti-periodic
            if not projection:
                raise NotImplementedError
            # common moment lower
            k = 4 + 3 * q
            ix = np.r_[np.arange(L), size + np.arange(k)]
            size += k
            a = np.c_[f, -p, np.zeros((len(f), k - 4))]
            add(ix, a, 0)
            h0 = 16 * interp(np.array([s]), n) @ (G + J + q * H)
            if q == 1:
                b = a.copy()
                b[:, :L] += 2 * v @ H
                b[:, L + 4 :] = -p[:, :3]
                add(ix, b, 0)
                S = np.linspace(0, 2, 13)
                K = np.c_[S * 0 + 56, 12 + 8 * S, 6 + 12 * S - 4 * S**2]
                add(ix, np.c_[np.tile(np.c_[h0, M[None, :]], (len(K), 1)), K], 256)
            else:
                add(ix, np.c_[h0, M[None, :]], 256)
    i, j, v = map(np.concatenate, zip(*cols))
    LP = csr_matrix((v, (i, j)), shape=(tot, size))
    res = linprog(
        np.r_[c, np.zeros(size - L)],
        -LP,
        -np.concatenate(rhs),
        bounds=(None, None),
        method="highs-ipm",
    )
    if verbose:
        print(tot, size, res.message, res.fun)
        print(np.round(res.x[:L], 4))
    return res.fun


if __name__ == "__main__":
    for a in range(21):
        h = a / 20
        print(h, moments(h), flush=True)
