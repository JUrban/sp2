"""Cross-center consistency at diagonals of squared length two (contact one)."""

import sys
import networkx as nx
import numpy as np
from itertools import combinations
from functools import lru_cache as memo
from linecheck import read
from scipy.optimize import linprog


def diagrams():
    yield np.zeros((1, 1), int)
    for k in range(2, 17):
        if k >= 3:
            yield 2 * nx.to_numpy_array(nx.cycle_graph(k), dtype=int)
        for H in nx.nonisomorphic_trees(k):
            if max(dict(H.degree()).values()) > 4:
                continue
            A = nx.to_numpy_array(H, dtype=int) * 2
            if np.linalg.eigvalsh(A)[-1] > 4.000001:
                continue
            yield A
            if k <= 9:
                for i, j in H.edges():
                    C = A.copy()
                    C[i, j] = C[j, i] = 3
                    if np.linalg.eigvalsh(C)[-1] < 4.000001:
                        yield C


def stat(M):
    m = len(M)
    t = int(np.linalg.eigvalsh(M)[-1] > 3.999999)
    A = (M != 0).astype(int)
    D = A.sum(axis=1)
    K = D[:, None] + D[None, :] - A @ A
    return (
        m,
        m - t,
        int(D.sum()),
        int(D @ D),
        int((M == 3).sum()),
        int(K[M == 3].sum()),
        int(K[M == 2].sum()),
    )


def allrows():
    diags = sorted(set(stat(A) for A in diagrams()))
    print("connected statistics", len(diags))
    V = [{(0,) * 7}] + [set() for _ in range(15)]
    for v in diags:
        for i in range(v[1], 16):
            for w in V[i - v[1]]:
                V[i].add(tuple(x + y for x, y in zip(w, v)))
    print("components", list(map(len, V)))
    recs = sorted(set().union(*V[1:]))
    B = []
    for m, r, h, k, j, p, q in recs:
        d = m * (m - 1) - h
        f = m * (m - 1) * (m - 2) - (2 * m - 3) * h + k
        B.append((m, d, f, m * j - p, m * (h - j) - q))
    X = np.unique(np.array(B, dtype=int), axis=0)
    print("rows", len(X))
    return X


def scores(N, B, t, Q):
    d = f = a = b = w = 0
    for (x, y, z, u, v, h), s in Q.items():
        if x:
            continue
        w += s
        if y != 4 or z != 4:
            continue
        d += s
        if u != 4 or v != 4:
            continue
        f += s
        a += s * (h == 1)
        b += s * (h == 2)
    return w, d, f, a, b


def target(n, t):
    w, d, f, a, b = t
    return np.array(
        [1.0, 2.0 * (n - 2) * d / w] + [4.0 * (n - 2) * (n - 3) * k / w for k in (f, a, b)]
    )


def bound(X, t, n):
    y = target(n, t)
    A = X / X[:, 0, None]
    res = linprog(
        y,
        A_ub=-A,
        b_ub=np.zeros(len(A)),
        bounds=(-1.0, 1.0),
        method="highs",
        options={"threads": 1},
    )
    print("at", n, y.round(5), res.fun, res.x)
    if res.fun < -1e-8:
        loc = np.max(abs(res.x))
        for k in range(1, 10001):
            u = np.rint(res.x * k / loc).astype(int)
            if np.max(abs(res.x * k / loc - u)) < 1e-6:
                print("cut", u, np.min(X @ u), u @ y)
                break
    else:
        z = -res.ineqlin.marginals
        print(
            "blend",
            [(round(float(z[i]), 5), tuple(map(int, X[i]))) for i in np.flatnonzero(z > 1.0e-6)],
        )


if __name__ == "__main__":
    X = allrows()
    for path in sys.argv[1:]:
        data = read(path)
        t = scores(*data)
        for n in [2500, 2293, 2160]:
            bound(X, t, n)
