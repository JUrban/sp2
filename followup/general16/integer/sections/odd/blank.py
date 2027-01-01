"""Positive pair counts on the marks of an empty row of small period."""

from quot import acts, kinds, orbits
from triangle import gegen
import numpy as np
from scipy.optimize import linprog


def instance(i):
    v, D, p, r, f = acts(i)
    t = orbits(p)
    n = len(r)
    h = n // 256
    q = 2 if i < 4 else h
    a = kinds()[2][i]
    beta = np.stack((a[0] * 0, a[0], a[1], a[0] + a[1])) if q == 2 else np.arange(h)[:, None] * a
    freqs = (r[:256][None, :, :] * q + beta[:, None, :]).reshape(n, 8)
    H = np.cos(np.pi * (freqs @ r.T % (2 * q)) / q)
    S = np.eye(t.max() + 1)[t]
    N = S.sum(axis=0)
    F, ids = np.unique((H @ S).round(8), axis=0, return_index=True)
    F = H[ids] @ S / N
    assert len(F) == len(N)
    rep = np.unique(t, return_index=True)[1]
    assert (
        np.max(
            abs(
                F @ np.diag(N) @ F.T
                - n
                * np.diag(
                    1 / np.bincount(np.unique((H @ S).round(8), axis=0, return_inverse=True)[1])
                )
            )
        )
        < 1e-5
    )
    return h, F, v[rep], N


def solve(i):
    h, F, D, N = instance(i)
    a, b = np.indices((len(N), 5))
    gs = gegen(8, 1 - np.arange(5) / 2, 4)
    out = []
    for pair, even in [(False, False), (False, True), (True, False), (True, True)]:
        ok = (D[a] + b >= 4) | ((D[a] == 0) & (b == 0))
        if even:
            ok &= (D[a] + b) % 2 == 0
        if pair:
            ok &= (D[a] >= b) | ((D[a] == 0) & (b == 4))
        u = a[ok]
        v = b[ok]
        P = (F[:, None, u] * gs[None, :, v]).reshape(-1, len(u))
        Q = [(u == 0) & (v == 0)]
        if pair:
            Q.append((u == 0) & (v == 4))
        c = linprog(-np.ones(len(u)), -P, np.zeros(len(P)), np.array(Q), np.ones(len(Q)))
        assert c.success
        out.append(round(-c.fun, 6))
    print(i, len(N), 16 * h, out, flush=True)


if __name__ == "__main__":
    for i in range(15):
        solve(i)
