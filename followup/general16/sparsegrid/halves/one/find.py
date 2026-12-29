"""Refit the integer multipliers from the root sets alone (NumPy and SciPy)."""

import lzma, sys
from itertools import product, combinations
import numpy as np
from scipy.optimize import linprog


def data():
    a = np.loadtxt("frames.txt", dtype=np.int16).reshape(15, 16, 16)[:, :8, :8]
    T = np.concatenate([a, -a], axis=2).transpose(0, 2, 1).reshape(240, 8)
    I = np.eye(8, dtype=np.int16)
    R = [
        s * I[i] + t * I[j]
        for i, j in combinations(range(8), 2)
        for s, t in product([-2, 2], repeat=2)
    ]
    X = []
    for word in product([-1, 1], repeat=8):
        (R if np.prod(word) == 1 else X).append(word)
    for i in range(8):
        for h in range(1, 8):
            mask = [j for j in range(8) if ((i ^ j) & h).bit_count() % 2]
            for s in [-2, 2]:
                for signs in product([-1, 1], repeat=4):
                    x = s * I[i]
                    x[mask] = signs
                    X.append(x)
    X = np.array(sorted(map(tuple, X)), dtype=np.int16)
    return np.array(R, np.int16), X, T


R, X, T = data()
rp = T @ R.T // 4
xp = T @ X.T // 4
legal = X @ R.T


def conj(i):
    return i // 16 * 16 + np.array([j for j in range(16) if j % 8 != i % 8])


J = np.stack([conj(i) for i in range(240)])


def matrices(P, y, charts, h=True, b=True):
    endpoints = rp[:, P] == 2
    cost = 16 - 8 * endpoints.sum(axis=1)
    proj = xp[:, y]
    Q = proj == 2
    M = Q[charts].astype(np.int8)
    A = [M]
    D = [cost[charts]]
    Z = [32 * charts]
    if b:
        e = J[charts].T
        axis = rp[:, P]
        A.extend(M[None, :, :] * (1 + proj[e]))
        D.extend(cost[charts] - 4 * (axis[e] * endpoints[charts]).sum(axis=2))
        Z.extend(32 * charts + 1 + np.arange(14)[:, None])
    if h:
        ci, r = np.where(rp[charts][:, P] == 1)
        A.append(((legal[y][:, P].T[r] == -2) + np.int8(1)) * M[ci])
        D.append(cost[charts][ci])
        Z.append(32 * charts[ci] + 15 + r)
    c = np.vstack(A).astype(np.int8)
    d = np.concatenate(D)
    u = np.concatenate(Z)
    a = np.where((2 * c.sum(axis=1) > d))[0]
    return c[a], d[a], u[a]


def fit(P):
    P = np.array(P)
    y = np.where(np.all(np.isin(legal[:, P], [2, -2, -4, -6]), axis=1))[0]
    target = 256 - 16 * len(P)
    order = np.argsort((rp[:, P] == 1).reshape(15, -1).sum(axis=1), kind="stable")
    big = len(y) > 500
    for k, h, b in [(4, True, False), (5, True, True), (15, True, True)]:
        charts = (16 * order[:k, None] + np.arange(16)).ravel()
        A, D, U = matrices(P, y, charts, h, b)
        q = linprog(
            -np.ones(len(y)),
            A,
            D,
            bounds=(0, 2),
            options={"threads": 1, "time_limit": 30},
            method="highs-ipm" if big else "highs-ds",
        )
        if q.fun is None or -q.fun >= target + 0.99:
            continue
        # round weights up
        z = np.flatnonzero((-q.ineqlin.marginals) > 1e-8)
        for scale in [24, 120, 840, 5040, 100000, 10000000]:
            w = np.ceil(-scale * q.ineqlin.marginals[z] - 1e-7).astype(np.int64)
            upper = int(D[z] @ w + 2 * np.maximum(scale - w @ A[z], 0).sum())
            if upper < (target + 1) * scale:
                return [P.tolist(), scale, np.column_stack([U[z], w]).tolist()], (
                    len(y),
                    -q.fun,
                    upper / scale,
                    k,
                    b,
                    len(w),
                )
    return None, (len(y), -q.fun if q.fun is not None else -1)


if __name__ == "__main__":
    # Extract only each list of root indices. Ignore all weights and other data.
    with lzma.open("witness.xz", "rt") as f:
        cases = [[int(t) for t in w[1 : 1 + int(w[0])]] for w in map(str.split, f)]
    for i, P in enumerate(cases):
        v, stats = fit(P)
        if v is None:
            raise ArithmeticError((i, P, stats))
        p, d, a = v
        print(len(p), *p, d, len(a), *(t for q in a for t in q))
        if (i + 1) % 200 == 0 or i + 1 == len(cases):
            print(i + 1, "refits", file=sys.stderr)
