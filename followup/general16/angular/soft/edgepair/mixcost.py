"""Sampled radial and triangle moments. No certified density estimates."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from both import zonal


def gang(t, k, d=16):
    return np.moveaxis(zonal(np.asarray(t), k, d), 0, -1)


from transfer import lag, lp
from kernel import C
from itertools import combinations_with_replacement, permutations
from scipy import sparse
import cvxpy as cp
import numpy as np
import time, os


def wprofile(r, U=7120, c=5550, d=83):
    a = lp(c, U, d=d, ret=True)
    z = a["z"]
    s = r + 4.0
    return np.exp(-2 * s) * C * (lag(16, d, 4 * s) @ z[:-1]) / z[-1]


def triangles(x, bins=125):
    n = len(x)
    a = []
    count = 0
    for triple in combinations_with_replacement(range(n), 3):
        for i, j, k in set(permutations(triple)):
            a.append([i, j, k, x[k], count])
        count += 1
    for i, j in combinations_with_replacement(range(n), 2):
        top = x[i] + x[j] + 2 + 2 * np.sqrt((2 + x[i]) * (2 + x[j]))
        for z in np.linspace(1.0, top, bins):
            a.append([i, j, -1, z, count])
            if i != j:
                a.append([j, i, -1, z, count])
            count += 1
    a = np.asarray(a)
    i, j, k, z, u = a.T
    i, j, k, u = [v.astype(int) for v in [i, j, k, u]]
    return i, j, k, z, u


def cost(r, objective, m=14, bins=141, restr=(), caps=True):
    st = time.time()
    x = r / 2
    i, j, k, z, u = triangles(x, bins=bins)
    M = max(u) + 1
    n = len(r)
    T = cp.Variable(M, nonneg=True)
    y = cp.Variable(n, nonneg=True)
    N = 7000.0
    h = (1 + r / 4.0) ** (-7)
    t = (2 + x[i] + x[j] - z) / (2 * np.sqrt((2 + x[i]) * (2 + x[j])))
    P = gang(t, m)
    cond = []
    for l in range(m + 1):
        U = sparse.csr_matrix((P[:, l] * h[i] * h[j], (i * n + j, u)), shape=(n * n, M))
        R = cp.reshape(U @ T, (n, n), order="C") + cp.diag(cp.multiply(h**2 / N, y))
        if not l:
            b = cp.reshape(cp.multiply(h, y), (n, 1), order="C")
            cond.append(3 * cp.bmat([[R, b], [b.T, np.ones((1, 1))]]) >> 0.0)
        else:
            cond.append((1000.0 if l < 6 else 7000.0) * R >> 0.0)

    def q(v, cam):
        U = sparse.csr_matrix((v, (cam, u)), shape=(n, M))
        return U @ T

    if caps:
        for H, E in [(0.6, 2.0), (0.35, 1.0)]:
            F = np.maximum(0, 1 - (x[j] + z) / H) ** E
            cond.append(q(F, i) * N / 576 <= y)
    wid = cp.Parameter(n, nonneg=True)
    bound = cp.Parameter(nonneg=True)
    cond.append((wid @ y) <= bound)

    def limit(v):
        U = sparse.csr_matrix((np.ones(len(i)), (n * i + j, u)), shape=(n * n, M))
        return cp.reshape(U @ T, (n, n), order="C") @ v + cp.multiply(v / N, y)

    dom = limit(wid) <= bound * y
    cond.append(dom)
    for a, b in restr:
        cond.extend([a @ y <= b / N, limit(a) <= (b / N) * y])
    prob = cp.Problem(cp.Maximize(objective @ y), cond)

    def run(a, b):
        wid.value = a
        bound.value = b / N
        try:
            prob.solve(
                solver="CLARABEL",
                max_iter=120,
                tol_gap_abs=1.0e-8,
                tol_gap_rel=1.0e-8,
                tol_feas=1.0e-8,
                max_threads=1,
            )
        except Exception as e:
            print(e)
            return
        if prob.value is None or y.value is None:
            print(prob.status)
            return
        print(
            np.round(a, 3),
            "B",
            b,
            prob.status,
            "score %.4f" % (prob.value * N),
            "time",
            round(time.time() - st, 2),
            "n",
            np.round(y.value * N, 1),
            "share",
            np.round(objective * y.value * N, 1),
            "resid %.2g" % max(float(np.max(k.violation())) for k in cond),
            flush=True,
        )
        return y.value * N

    return run


def test(r, limit=7120, c=5550, slope=2.4):
    p = wprofile(r, limit, c)
    print("r", r, "score", np.round(p, 5), flush=True)
    W = cost(r, p, m=int(os.getenv("M", 14)), bins=int(os.getenv("BINS", 125)))
    W(np.zeros_like(p), 7000.0)
    for b in [7000, 7100]:
        for high in np.r_[0.0, 0.024, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5]:
            if slope > 0:
                w = (1.0 + 0.25 * r) ** (-4 * slope)
            else:
                w = p
            W(np.maximum(0, np.where(r <= high + 1.0e-8, w, 0.0)), b)


if __name__ == "__main__":
    j = int(sys.argv[1])
    if j == 1:
        r = np.r_[0.0, 0.024, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 0.75, 1.0, 1.4]
    if j == 2:
        r = np.r_[0.0, 0.05, 0.1, 0.15, 0.2, 0.35, 0.55, 0.95]
    if j == 3:
        r = np.r_[0.0, 0.01, 0.024, 0.05, 0.075, 0.1, 0.15, 0.2]
    if j == 4:
        r = np.r_[0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5]
    test(r, *map(float, sys.argv[2:]))
