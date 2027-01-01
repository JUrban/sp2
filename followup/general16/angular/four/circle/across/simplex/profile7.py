"""Conditional distribution of a small cap around a pair of angular marks."""

import sys
from itertools import combinations_with_replacement, combinations
from linecheck import read
import numpy as np
from scipy.optimize import linprog

T = [-4, -2, -1, 0, 1, 2, 4]


def compatible(a, b, U):
    k = len(U)
    S = [7 * j - 4 * (a + b) for j in U]
    r = 4 * (8 * 63 - 8 * a * a - 8 * b * b - 2 * a * b) * 7 - 9 * sum(i * i for i in S)
    return r >= 0 and 9 * sum(S) ** 2 <= r * (7 - k)


def allrows(a, b, Q):
    if (a, b) in [(-4, -4), (4, 4)]:
        return
    L = [i for i in T if Q[-1, a, b, 4, 4, i]]
    for k in range(8):
        for P in combinations_with_replacement(L, k):
            if not compatible(a, b, P):
                continue
            if any(not Q[j, 4, u, 4, v, 4] for (u, v) in combinations(P, 2) for j in (a, b)):
                continue
            if any(not Q[u, v, 4, w, 4, 4] for (u, v, w) in combinations(P, 3)):
                continue
            yield [P.count(i) for i in T]


def experiment(file, n):
    _, _, _, Q = read(file)
    bad = []
    for a, b in combinations_with_replacement(T, 2):
        if a + b < 0 or (a, b) == (4, 4):
            continue
        L = np.array(list(allrows(a, b, Q)))
        p = sum(v for (i, j, k, x, y, z), v in Q.items() if (i, j, k) == (-1, a, b))
        if not p:
            continue
        y = np.array([2 * (n - 3) * Q[-1, a, b, 4, 4, i] / p for i in T])
        s = linprog(-y, A_ub=L, b_ub=np.ones(len(L)), bounds=[(-100, 100)] * len(T))
        r = -s.fun
        print(
            a,
            b,
            "profiles",
            len(L),
            "mean",
            round(y.sum(), 5),
            "max",
            L.sum(axis=1).max(),
            "dual",
            round(r, 8),
        )
        if r > 1 + 1.0e-6:
            bad.append((a, b, r))
            print("  inequality", np.round(s.x, 5), "data", np.round(y, 5))
    print("detected", len(bad))


if __name__ == "__main__":
    experiment(sys.argv[1], int(sys.argv[2]))
