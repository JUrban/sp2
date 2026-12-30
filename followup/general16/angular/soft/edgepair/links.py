"""Small supported-angle models for counts of common neighbors of a triangle.

The near-contact modes deliberately replace the heights in the second-level
moment matrices by 1/2. All output is diagnostic.
"""

from functools import lru_cache
import numpy as np
import cvxpy as cp
from scipy import sparse
from scipy.optimize import linprog
from both import cases, triples, zonal
import sys


@lru_cache(None)
def rank(n, s):
    if s < -1 - 1.0e-7:
        return 1.0
    if s < -1.0e-6:
        return min(n + 1, int(1 - 1 / s + 1.0e-7))
    if s < 1.0e-7:
        return 2 * n
    P = zonal(np.linspace(-1, s, 2001), 16, n)[1:]
    ans = linprog(np.ones(len(P)), P.T, -np.ones(P.shape[1]))
    return 1 + ans.fun if ans.success else 1.0e4


def degree(t):
    if t < -0.5:
        return 0
    if t <= -0.5 + 1.0e-9:
        return 1
    return rank(14, t / (1 + 2 * t))


def caps(t, width, linear):
    g = np.repeat(np.eye(3)[None], len(t), axis=0)
    g[:, 0, 1] = g[:, 1, 0] = t[:, 0]
    g[:, 0, 2] = g[:, 2, 0] = t[:, 1]
    g[:, 1, 2] = g[:, 2, 1] = t[:, 2]
    a = np.linalg.pinv(g, rcond=1.0e-9).sum(axis=1) / 2
    L = a.sum(axis=1) / 2
    P = a.clip(min=0).sum(axis=1)
    Q = np.maximum(0, L - width * P) ** 2 / L
    bound = np.where(Q > 0.5000001, np.floor(1 / np.maximum(1.0e-8, 2 * Q - 1) + 1.0e-8), 7000.0)
    if not width:
        bound = np.minimum(
            bound, np.where(L > 0.5000001, 14 + (np.linalg.det(g) < 1e-10).astype(int), 7000)
        )
        bound[
            (np.max(abs((g @ a[:, :, None])[:, :, 0] - 0.5), axis=1) > 1.0e-5) | (L > 1 + 1.0e-7)
        ] = 0
    if linear:
        k = np.arange(1, 181)[None, :]
        v = L[:, None] * k
        vals = k - (v - np.sqrt(v * (k + 1) / 2)).clip(0) / (width * P[:, None])
        ok = (bound < 180) | (vals[:, -1] < 0)
        bound[ok] = np.minimum(bound[ok], np.max(vals[ok], axis=1))
    return bound


def price(t, a, i, j, k, R, p, c):
    T, N, M = t[i], t[j], t[k]

    def view(values):
        return sparse.csr_matrix((values, (i, a)), shape=(len(t), R.shape[0])) @ R

    g = 1 + t

    def charge(val, h):
        c.append(10 * (500 * view(val) - cp.multiply(h, p)) <= 0)

    opt = np.maximum(0, N + M) ** 2
    charge(np.maximum(0, opt - 1 - T), np.where(t <= 0, np.minimum(g, -15 * t), 0))
    charge(np.maximum(0, np.minimum(0, N + M) ** 2 - 1 - T), g)
    charge(np.maximum(0, (N - M) ** 2 - 1 + T), 2 * (1 - t))
    for q in range(3, 10):
        charge(np.maximum(0, (q - 1) * opt - q * (1 + T)), (q - 2) * np.maximum(0, q - 1 - q * g))
    for ee in [10, 20, 40, 70, 100, 200, 500]:
        lim = np.zeros(len(t))
        for ji, tt in enumerate(t):
            if tt >= 0:
                lim[ji] = 7000
                continue
            L = 1 + tt
            qx = np.arange(1, 80)
            value = qx - ee * np.maximum(qx - np.sqrt(L * qx * (qx + 1)), 0)
            if tt < -0.06:
                value[qx > 16] = 0
            lim[ji] = max(0, value.max())
        charge(np.maximum(0, 1 - ee * (1 - N - M)), lim)


def run(t, name, child=True, triangle=True, other=False, width=0.0, linear=False):
    n = len(t)
    c = []
    p = cp.Variable(n, nonneg=True)
    obj = p
    weight = (t == 0.5).astype(float)
    if width:
        weight = (
            np.maximum(0, 1 - (0.5 - t) / width) if linear else np.array(t >= 0.5 - width, float)
        )
    D = 1.0
    for r in range(1 + int(child)):
        s, h, l = (7000.0, 500.0, 10) if r == 0 else (500.0, 150.0, 3)
        v = t if r == 0 else (4 * t - 1) / 3
        ok = v >= -1.0 - 1.0e-9
        if not ok.all():
            c.append(p[~ok] == 0)
        c.append(10 * (D + s * zonal(v.clip(-1, 1), 20, 16 - r)[1:] @ p) >= 0)
        a, i, j, k = triples(v.clip(-1, 1))
        yes = ok[i] & ok[j] & ok[k]
        i, j, k = i[yes], j[yes], k[yes]
        _, a = np.unique(a[yes], return_inverse=True)
        U, V, W = v[i], v[j], v[k]
        z = (W - U * V) / np.sqrt(np.maximum(1.0e-16, (1 - U * U) * (1 - V * V)))
        Z = zonal(z.clip(-1, 1), l, 15 - r)
        R = cp.Variable(max(a) + 1, nonneg=True)
        if not r:
            if other:
                price(t, a, i, j, k, R, p, c)
            old = R
            place = np.full((n, n, n), -1)
            place[i, j, k] = a
        elif triangle:
            use = (i <= j) & (j <= k)
            ix = np.c_[i[use], j[use], k[use]]
            prior = place[tuple(ix.T)]
            assert min(prior) >= 0
            c.append(
                30 * (h * R[a[use]] - cp.multiply(caps(t[ix], width, linear), old[prior])) <= 0
            )
        if not r:
            y = cp.Variable(n, nonneg=True)
            c.append(
                100
                * (
                    y
                    - sparse.csr_matrix((weight[i] * weight[j], (k, a)), shape=(n, R.shape[0])) @ R
                )
                == 0
            )
            if not other:
                c.append(10 * (h * y - cp.multiply([degree(q) for q in t], p)) <= 0)
        for q in range(l + 1):
            mat = sparse.csr_matrix((Z[q], (i * n + j, a)), shape=(n * n, R.shape[0]))
            H = h * cp.reshape(mat @ R, (n, n), order="C") + cp.diag(p)
            if q == 0:
                x = cp.reshape(p, (n, 1), order="C")
                c.append(20 * cp.bmat([[H / s, x], [x.T, cp.reshape(D, (1, 1), order="C")]]) >> 0)
            else:
                J = np.flatnonzero(v > -1 + 1.0e-9)
                c.append(H[J, :][:, J] >> 0)
        if not r:
            D = weight @ p
            p = y
    prob = cp.Problem(cp.Maximize(cp.sum(obj)), c)
    prob.solve(
        solver="CLARABEL",
        max_iter=120,
        tol_gap_abs=1.0e-8,
        tol_gap_rel=1.0e-8,
        tol_feas=1.0e-8,
        max_threads=1,
    )
    print(
        name,
        child,
        triangle,
        width,
        linear,
        prob.status,
        "score",
        round(1 + prob.value * 7000, 4),
        "residual",
        round(max(float(np.max(k.violation())) for k in c), 9),
        flush=True,
    )


if __name__ == "__main__":
    j = int(sys.argv[1])
    if j in [0, 2, 3]:
        t = cases(j)
        for child, triangle in [(False, False), (True, False), (True, True)]:
            run(t, j, child, triangle)
    else:
        t = np.array(
            [
                -0.91,
                -0.625,
                -0.50,
                -0.405,
                -0.375,
                -0.25,
                -0.2,
                -0.125,
                -0.0625,
                0,
                0.106,
                0.197,
                0.205,
                0.25,
                0.5,
            ]
        )
        if j == 4:
            t = np.sort(np.r_[t, 0.4999])
        if j == 5:
            t = np.sort(np.r_[t, 0.4995, 0.497])
        run(t, j, False, False, True)
        run(t, j, True, True, True)
        run(t, j, True, True, True, 0.0011)
        run(t, j, True, True, True, 0.004, True)
