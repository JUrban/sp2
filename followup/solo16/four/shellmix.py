import numpy as np
from math import sqrt
import cvxpy as cp
from itertools import combinations_with_replacement
from time import time
import sys


def gang(t, k=40, d=16):
    t = np.asarray(t)
    z = [np.ones_like(t), t]
    for i in range(1, k):
        z.append(((2 * i + d - 2) * t * z[-1] - i * z[-2]) / (i + d - 2))
    return np.stack(z, axis=-1)


def solve(k=26, cut=10, m=3, layers=1, pr=0, beta=41.599, step=12, amax=None, rads=None):
    t0 = time()
    rads = np.arange(4, 4 + 2 * m, 2) if rads is None else np.array(rads)
    m = len(rads)
    shellwt = np.array(
        [4320, 61440, 522720, 2211840, 8960640, 22609920, 72000000, 132000000][:m], float
    )
    norm = shellwt**0.5
    N = cp.Variable(m, nonneg=True)
    M = cp.multiply(N, shellwt)
    T = {}
    R = {}
    pairs = {}
    C = []
    for i, j in combinations_with_replacement(range(m), 2):
        a, b = rads[i], rads[j]
        L = sqrt(a * b)
        hi = a + b + 2 * L
        lo = max(4.0, a + b - 2 * L)
        flip = np.linspace(cut, hi, round(step * (hi - cut)) + 1) if cut <= hi else []
        t = np.unique(
            np.round(np.r_[rads, np.arange(4, cut, 2), flip, lo if lo >= cut else cut], 7)
        )
        t = t[(t <= hi + 1e-7) & (t >= lo - 1e-7)]
        if amax and not (i or j):
            t = t[(t < 10.00001) | (t >= 11.99999)]
        z = (a + b - t) / (2 * L)
        K = gang(z, k)
        sc = np.clip(norm[i] * norm[j] * np.maximum(0, (1 - z * z)) ** 6.5 / step, 0.7, 1.0e6)
        if i == j:
            sc[-1] = 1.0
        x = cp.Variable(len(t), nonneg=True)
        y = cp.multiply(sc, x)
        R[i, j] = R[j, i] = K.T @ y + (N[i] if i == j else 0)
        pairs[i, j] = (t, y)
        if i == j and abs(hi - t[-1]) < 1e-8:
            C.append(y[-1] <= N[i])
        if not (i or j):
            if amax:
                C.append(cp.sum(cp.multiply(np.clip((t - 14) / 2, 0.0, 1.0), y)) <= N[i])
        for h, c in enumerate(rads):
            u = np.nonzero(np.abs(t - c) < 1e-7)[0]
            if not len(u):
                continue
            q = tuple(sorted((i, j, h)))
            if q in T and layers and max(q) < layers:
                r, s, z0 = T[q]
                C.append(y[u[0]] == norm[r] * norm[s] / (norm[i] * norm[j]) * z0)
            else:
                T[q] = (i, j, y[u[0]])
    for j in range(k + 1):
        A = cp.bmat(
            [
                [R[a, b][j] / (norm[a] * norm[b] if not j else 1.0) for a in range(m)]
                for b in range(m)
            ]
        )
        if not j:
            v = cp.reshape(N, (m, 1), order="C")
            A = cp.bmat([[np.ones((1, 1)), v.T], [v, A]])
        C.append(A >> 0)
    if beta == -1:
        obj = N[0]
    elif beta == -2:
        obj = N[1]
    else:
        obj = (beta * M[0] + M[1]) / (beta * 4320 + 61440)
    prob = cp.Problem(cp.Maximize(obj), C)
    sol = prob.solve(
        solver="CLARABEL",
        max_threads=1,
        max_iter=400,
        tol_gap_abs=1e-8,
        tol_gap_rel=1.0e-7,
        tol_feas=1.0e-8,
    )
    print(
        "result",
        k,
        cut,
        m,
        layers,
        beta,
        "ratio",
        sol,
        prob.status,
        "counts",
        np.round(M.value, 2).tolist() if sol else 0,
        round(time() - t0, 2),
        flush=True,
    )
    if sol and pr:
        for (i, j), (z, y) in pairs.items():
            w = y.value * norm[j] / norm[i]
            t = w > 1.0
            print(i, j, [(float(q), round(float(r), 2)) for q, r in zip(z[t], w[t])], flush=True)


if __name__ == "__main__":
    k, cut, m, layers, pr, step = list(map(int, sys.argv[1:7]))
    for beta in list(map(float, sys.argv[7:])):
        solve(k, cut, m, layers, pr, beta, step)
