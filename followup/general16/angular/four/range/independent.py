"""Checks on small instances independent of the symmetry projection.

The full moment matrices need no group calculation. In the endpoint
comparison we use an actual code and literal sums over its edges.
"""

import numpy as np
from itertools import permutations
from math import lcm
import sys

from law import Law, all_terms, moment, orbits
from squares import generators
from framecheck import make, weighted
from descent import indices, exact
from moments import factors, whiten
from zonal import evaluate


def direct(path):
    L = Law(path)
    for n in (2, 3, 4):
        for name, k, g in generators(L, n):
            r = (L.d - k) // 2
            m = n * (n - 1) // 2
            a = [L.index(t) for t in all_terms(r, m)]
            X = {L.index(t): moment(L.Y, g, L.index(t)) for t in all_terms(2 * r, m)}
            A = [[X[i + j] for i in a] for j in a]
            low = L.test((n, name), A)
            print("full", n, name, len(A), low, flush=True)


def empirical(d):
    assert d <= 16
    rng = np.random.default_rng(216)
    n = 8
    Z = rng.choice([-1, 1], size=(n, 16))
    H = Z @ Z.T // 2
    e, h = np.tril_indices(n, -1)
    assert np.min(H) > -8 and np.max(H[e, h]) < 8
    r = np.array(list(permutations(range(n), 4)))
    i, j = np.tril_indices(4, -1)
    X = H[r[:, i], r[:, j]]
    V = X[None, :, :] ** np.arange(d + 1)[:, None, None]
    L = Law.__new__(Law)
    L.d = d
    L.N = n
    L.vars = [(d + 1) ** i for i in range(6)]
    L.Y = {}
    for O in orbits(d):
        t = O[0]
        v = int(V[t, :, np.arange(6)].prod(axis=0).sum()) * 8 ** (d - sum(t))
        for a in O:
            L.Y[L.index(a)] = v
    L.norm = L.Y[0]
    assert L.norm == len(X) * 8**d
    return L, Z / 4, e, h


def univar(k):
    # Coefficients of an orthonormal Gegenbauer polynomial,
    # constructed in a separate recurrence.
    H = np.eye(k)
    for h in range(1, k - 1):
        H[h + 1] = ((2 * h + 14) * np.roll(H[h], 1) - h * H[h - 1]) / (h + 14)
    s = np.ones(k)
    for i in range(1, k):
        s[i] = s[i - 1] * (i + 13) / i
    return H * np.sqrt(s * (np.arange(k) + 7) / 7)[:, None]


def pairtest(d):
    L, Z, i, j = empirical(d)
    f = weighted(L)
    t = (Z @ Z.T)[i, j]
    e = (Z[i] + Z[j]) / np.sqrt(2 + 2 * t)[:, None]
    a = (Z[i] - Z[j]) / np.sqrt(2 - 2 * t)[:, None]
    X = np.stack([e @ e.T, e @ a.T, a @ e.T, a @ a.T]).reshape((4, -1))
    u, v = np.indices((len(t), len(t))).reshape((2, -1))
    worst = 0
    for m in range(d + 1):
        for q in range(m // 2 + 1):
            p = m - q
            r = len(indices(p, q))
            if not r:
                continue
            w = (d - m) // 2 + 1
            F = factors(t, p, q, d)
            K = evaluate(X, p, q)
            A = (F[u] @ K @ F[v].swapaxes(1, 2)).sum(axis=0) / len(t)
            den = lcm(*(c.denominator for line in exact(p, q) for g in line for c in g.values()))
            b = make(p, q, d, f)
            T = np.array(b, dtype=float) / (L.norm * (2 ** (m + 1)) * den)
            J = T.reshape((r, w, r, w)).transpose(1, 0, 3, 2).reshape((r * w, r * w))
            P = whiten(p, q, d) @ np.kron(univar(w), np.eye(r))
            B = P @ J @ P.T
            worst = max(worst, np.max(abs(B - A)) / max(1.0, np.max(abs(A))))
            np.testing.assert_allclose(A, B, atol=2.0e-7, rtol=2.0e-7)
    print(
        "All endpoint blocks at degree",
        d,
        "agree with a literal code sum.",
        round(worst, 12),
        flush=True,
    )


if __name__ == "__main__":
    pairtest(12)
    for name in sys.argv[1:]:
        direct(name)
