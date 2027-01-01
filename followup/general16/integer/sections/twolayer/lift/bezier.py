"""Exchange method with positive Bernstein polynomials on the half-angle."""

from sample import find
from itertools import combinations_with_replacement
from math import comb
import numpy as np
import sys, os


def layers(U, small=False):
    if not small:
        Z = np.array(list(combinations_with_replacement(range(len(U)), 8)))
    else:
        Z = np.unique(
            [
                [0] * r + [s] * i + [len(U) - 1] * (8 - r - i)
                for r in range(9)
                for i in range(9 - r)
                for s in range(len(U))
            ],
            axis=0,
        )
    n = len(Z)
    V = np.asarray(U)
    S = {(0, 0): np.ones(n)}
    T = {(0, -1): np.ones(n)}
    for t in Z.T:
        a, b, c, d = V[t].T
        for (i, j), v in list(S.items()):
            S[i + 1, j] = S.get((i + 1, j), 0) + b * v
            S[i, j + 1] = S.get((i, j + 1), 0) + d * v
        P = {}
        for (i, _), v in T.items():
            P[i, -1] = P.get((i, -1), 0) + a * v
            P[i + 1, -1] = P.get((i + 1, -1), 0) + c * v
        T = P
    S.update(T)
    weight = lambda x: x[0] + 4 * x[1] if x[1] >= 0 else 2 + 2 * x[0]
    C = sorted(S, key=lambda x: (weight(x), x[1]))
    q = np.array([weight(x) for x in C])
    F = np.array([S[x] for x in C]).T
    G = F / F[0]
    H = G.copy()
    H[:, [i for i, x in enumerate(C) if x[1] < 0]] *= -1
    I = np.r_[np.arange(n), n + np.flatnonzero(Z[:, -1] < len(U) - 1)]
    X = 2 - 4 * Z / (len(U) - 1)
    return np.vstack([G, H])[I], q, C, I, X


def vals(n):
    for i in range(n, -1, -1):
        a, b, c, d = [comb(i, j) / comb(n, j) for j in range(1, 5)]
        yield a, 2 * b - 1, 4 * c - 3 * a, 8 * d - 8 * b + 1


if __name__ == "__main__":
    n = int(sys.argv[1])
    find(layers(list(vals(n)), len(sys.argv) > 3), int(sys.argv[2]), wd=os.getenv("WD", "test"))
