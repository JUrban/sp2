"""Heuristic triple test on a fixed grid with optional conjectural parameters."""

import numpy as np
from itertools import combinations_with_replacement, permutations
from scipy import sparse
import cvxpy as cp
from shellmix import gang
from time import time
import sys


def solver(a, d=9, wd=16, slack=False, solver="CLARABEL", show=True, moments=0):
    start = time()
    a = np.array(sorted(set(np.round(a, 9))))
    m = len(a)
    i, j, k = np.array(list(combinations_with_replacement(range(m), 3))).T
    good = 64 - 4 * (a[i] ** 2 + a[j] ** 2 + a[k] ** 2) + 2 * a[i] * a[j] * a[k] >= -1.0e-7
    i, j, k = i[good], j[good], k[good]
    R = sorted(
        set((r, s, t, v) for v, row in enumerate(zip(i, j, k)) for r, s, t in permutations(row))
    )
    r, s, t, col = np.array(R).T
    e = len(i)
    print("start", d, m, e, len(R), flush=True)
    x = cp.Variable(e, nonneg=True)
    y = cp.Variable(m, nonneg=True)
    scale = np.sqrt(np.clip(1e3 * np.exp(-0.59 * np.maximum(0, (np.abs(a) - 0.4) ** 2)), 1, 1100))
    scale[0] = 1
    ynorm = scale**2
    xnorm = scale[i] * scale[j] * scale[k]
    z = cp.multiply(xnorm, x)
    w = cp.multiply(ynorm, y)
    C = []
    C.append(w[0] <= 1)
    M0 = float(sys.argv[6]) if len(sys.argv) > 6 else 0
    M1 = float(sys.argv[7]) if len(sys.argv) > 7 else 204
    E0 = (a[i] > -2) & (a[i] < -1) & (a[j] == 2) & (a[k] == 2)
    E1 = (a[i] == -2) & (a[j] == 2) & (a[k] == 2)
    P = cp.sum(z[E1])
    C += [cp.sum(z[E0]) <= M0 * w[-1], cp.sum(z[E0]) + P >= 2 * (w[-1] - M1)]
    C.append(P <= w[np.where(a == -2)[0][0]])
    C.append(P <= w[-1])
    C.append(cp.sum(z[E0]) <= 5 * (w[-1] - P))
    n = 4320
    C.append(cp.sum(w) == n - 1)
    mat = sparse.csr_matrix((np.ones(len(r)), (r, col)), shape=(m, e))
    C.append(mat @ z / (n - 2) == w)
    pairs = {(a[l], a[p], a[q]): z[b0] for l, p, q, b0 in R}
    ids = [
        (u, v)
        for u in a
        for v in a
        if v >= u
        and round(u + v, 6) in a
        and (-2, u, v) in pairs
        and (2, u, round(u + v, 6)) in pairs
        and (2, v, round(u + v, 6)) in pairs
    ]
    # if w is opposite v then b.w=2 and c.w=-2. if opposite c then v.w=b.w=-2
    h = cp.Variable(len(ids), nonneg=True)
    H = {}
    for l, (u, v) in enumerate(ids):
        z0 = round(u + v, 6)
        H[(u, v)] = H[(v, u)] = h[l] * 5000
        C.append(H[u, v] <= pairs[-2, u, v])
        C.append(H[u, v] <= pairs[2, u, z0])
        C.append(H[u, v] <= pairs[2, v, z0])
    C.append(sum(H.values()) == (n - 3) * P)
    # For a fixed angle t, W among S, the number of unmarked positive and negative neighbors is small
    for t0 in a:
        pp = sum(v for (i0, j0), v in H.items() if i0 + j0 == t0)
        pu = sum(v for (i0, j0), v in H.items() if i0 == t0)
        C.append(
            pp + (P if t0 == 2 else 0)
            <= sum(v for (p0, q0, k0), v in pairs.items() if p0 == t0 and q0 == 2)
        )
        C.append(
            pu + (P if t0 == -2 else 0)
            <= sum(v for (p0, q0, k0), v in pairs.items() if p0 == t0 and q0 == 2)
        )
        C.append(
            pu + (P if t0 == 2 else 0)
            <= sum(v for (p0, q0, k0), v in pairs.items() if p0 == t0 and q0 == -2)
        )

    C.append(1 + gang(a / 4, wd)[:, 1:].T @ w >= 0)

    sig = (a[t] - a[r] * a[s] / 4) / np.sqrt(
        np.maximum(1.0e-12, (4 - a[r] ** 2 / 4) * (4 - a[s] ** 2 / 4))
    )
    P = gang(np.clip(sig, -1, 1), d, 15)
    factors = np.sqrt(ynorm)
    M = []
    for j0 in range(d + 1):
        g = P[:, j0] / (factors[r] * factors[s])
        if j0:
            g[(r == 0) | (s == 0)] = 0
        A = sparse.csr_matrix((g, (r * m + s, col)), shape=(m * m, e))
        H = cp.reshape(A @ z, (m, m), order="C") + cp.diag(y)
        if j0:
            T = H[1:, 1:]
        else:
            v = cp.reshape(cp.multiply(factors, y), (m, 1), order="C")
            T = cp.bmat([[np.ones((1, 1)), v.T], [v, H]])
        M.append(T)
        C.append(T >> 0)
    obj = w @ np.array([0 if abs(i - round(i)) < 1e-8 else 1 for i in a]) if slack else -w[0]
    p = cp.Problem(cp.Maximize(obj), C)
    if solver == "CLARABEL":
        opt = dict(
            max_iter=100, tol_gap_abs=1.0e-5, tol_gap_rel=1.0e-7, tol_feas=1.0e-7, max_threads=1
        )
    elif solver == "SCS":
        opt = dict(eps=1.0e-4, max_iters=10000)
    else:
        opt = {}
    val = p.solve(solver=solver, verbose=False, **opt)
    print(
        "result",
        p.status,
        val if slack else val + 1,
        p.solver_stats.num_iters,
        time() - start,
        flush=True,
    )
    if w.value is not None:
        print(
            "angles",
            [(float(a[i]), round(float(h), 4)) for i, h in enumerate(w.value) if h > 0.005],
            flush=True,
        )
        for i0, x0 in enumerate(a):
            if x0 >= 0:
                continue
            row = np.zeros_like(a)
            for ia, ib, ic, iv in R:
                if ia == i0 and a[ib] == 2:
                    row[ic] = z.value[iv]
            if w.value[i0] > 0.05:
                print(
                    "cross",
                    x0,
                    "common 22,21,20,2z",
                    np.round(np.r_[row[-1], row[-2], row[-3], sum(row[:-3])] / w.value[i0], 4),
                )
        for j0, x0 in enumerate(a[-3:], 1):
            p0 = m - 4 + j0
            row = np.zeros_like(a)
            for ia, ib, ic, iv in R:
                if ia == p0 and a[ib] == 2:
                    row[ic] = z.value[iv]
            print(
                "C",
                x0,
                [
                    (float(t0), round(float(n0) / w.value[-1], 3))
                    for t0, n0 in zip(a, row)
                    if n0 > 0.001
                ],
            )
        print("NCP", M0, M1, w.value[-1], sum(z.value[E1]), sum(z.value[E0]), flush=True)
        return w.value, z.value


if __name__ == "__main__":
    h = float(sys.argv[1])
    d = int(sys.argv[2])
    g = float(sys.argv[3])
    slack = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    a = np.r_[np.arange(-4, g + 1.0e-7, h), -2, -1, 0, 1, 2]
    solver(a, d, slack=slack, solver=sys.argv[5] if len(sys.argv) > 5 else "CLARABEL")
