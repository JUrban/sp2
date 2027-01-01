"""All orbits for the scalar pair LP, including allowed long distances."""

import numpy as np
from scipy.optimize import linprog
from one import single
from math import comb


def hmatrix(fold=True):
    # H / 4H or H / 4Z^8. For the latter we have one irrationality.
    freq = []
    X, Y = [], []
    for a in range(9):
        for b in range(9 - a):
            if not fold or a % 2 == 0:
                freq.append((a, b, 1))
                if b == 0:
                    freq.append((a, b, -1))
            if not fold or 2 * b + a <= 8:
                X.append((a, b))
        if not fold or a <= 4:
            Y.append(a)
    F = []
    for a, b, s in freq:
        t = {(0, 0): 1}
        for c, d in [(0, -1)] * a + [(-2, 1)] * b + [(2, 1)] * (8 - a - b):
            u = {}
            for (i, j), v in t.items():
                for p, q, w in [(0, 0, 1), (1, 0, c), (0, 1, d)]:
                    u[i + p, j + q] = u.get((i + p, j + q), 0) + w * v
            t = u
        xi = [t[i, j] / (2 if fold and 2 * j + i == 8 else 1) for i, j in X]
        yi = [0] * len(Y)
        if b == 0:
            A = s * 2 ** (8 - a / 2)
            for i in Y:
                yi[i] = (
                    A
                    * sum((-1) ** j * comb(a, j) * comb(8 - a, i - j) for j in range(i + 1))
                    / (2 if fold and i == 4 else 1)
                )
        F.append(xi + yi)
    q = [i + 4 * j for i, j in X] + [2 + 2 * i for i in Y]
    F = np.array(F)
    assert F.shape == (len(q), len(q)) and F[0].sum() == 65536 * (2 - fold)
    assert max(abs(F[1:].sum(axis=1))) < 1e-8
    G = F / F[0] @ F.T
    assert np.max(abs(G - np.diag(np.diag(G)))) < 1e-7
    return F, np.array(q)


def test(A, B, volume):
    F, d = A
    G, e = B
    i, j = np.where(d[:, None] + e >= 4)
    if A is B:
        i, j = i[i <= j], j[i <= j]
    print(len(F), len(G), len(i))
    L = F[:, None, i] * G[None, :, j]
    if A is B:
        L = (L + L.transpose(1, 0, 2)) / 2
        L = L[np.triu_indices(len(F))]
    L = L.reshape(-1, len(i))
    # Symmetric normalization
    U = F[0, i] * G[0, j]
    L /= np.sqrt(U)
    V = (-L.min(axis=1)).clip(min=0.1)
    L /= V[:, None]
    c = linprog(-np.sqrt(U), -L, 1 / V, options={"time_limit": 30})
    print(c.message, flush=True)
    if c.success:
        goal = F[0].sum() * G[0].sum() / volume
        print(
            "count",
            1 - c.fun,
            "target",
            goal,
            "ratio",
            (1 - c.fun) / goal,
            "low",
            np.min(1 + V * (L @ c.x)),
        )
    return c


if __name__ == "__main__":
    F, d = single()
    E = (np.array(F), np.array(d))
    for fold in [True, False]:
        A = hmatrix(fold)
        test(A, E, 512)
        if fold:
            test(A, A, 64)
