"""Effect of excluding near sum relations. Floating point diagnostic."""

import sys
import numpy as np
import cvxpy as cp
from time import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "solo16/four"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cone"))
from fit import terms, pp
from itertools import combinations_with_replacement, permutations
from scipy import sparse
from shellmix import gang


def solve(c, X, d=7, n=4320, mode=0, hmin=0, pr=0, M=0, occ=1, disk=0):
    t = np.unique(
        np.r_[
            c,
            np.linspace(c, 2, 3),
            2,
            2.25,
            2.5,
            2.69,
            2.75,
            2.78,
            2.80,
            np.sqrt(8),
            2.85,
            2.87,
            2.89,
            2.91,
            2.93,
            2.95,
            2.97,
            3.0,
            3.04,
            3.10,
            3.2,
            3.25,
            3.30,
            3.35,
            3.40,
            3.48,
            3.55,
            3.65,
            3.78,
            X,
        ]
    )
    if M == 1:
        t = np.unique(np.r_[c, 2, 2.5, 2.8, 2.828427, 2.87, 2.90, 2.93, 2.95, 3, 3.15, 3.22, X])
    a = np.array(sorted(set(np.round(np.r_[-t[t <= X], -1, 0, 1, 2], 8))))
    m = len(a)
    i, j, k = np.array(list(combinations_with_replacement(range(m), 3))).T
    good = 64 - 4 * (a[i] ** 2 + a[j] ** 2 + a[k] ** 2) + 2 * a[i] * a[j] * a[k] >= -1.0e-6
    if mode & 1:
        good &= ~((a[i] > -2) & (a[i] < -1) & (a[j] == 2) & (a[k] == 2))
    if mode & 2:
        good &= ~((a[i] == -2) & (a[j] == 2) & (a[k] == 2))
    if mode & 4:
        good &= ~((a[k] <= -c) & (a[i] + a[j] + a[k] > -6 + 1e-8))
    i, j, k = i[good], j[good], k[good]
    R = sorted(
        set((r, s, t, v) for v, row in enumerate(zip(i, j, k)) for r, s, t in permutations(row))
    )
    r, s, t, col = np.array(R).T
    e = len(i)
    x = cp.Variable(e, nonneg=True)
    y = cp.Variable(m, nonneg=True)
    scale = np.sqrt(np.clip(1e3 * np.exp(-0.74 * np.maximum(0, (np.abs(a) - 0.4) ** 2)), 1, 1100))
    ynorm = scale**2
    xnorm = scale[i] * scale[j] * scale[k]
    z = cp.multiply(xnorm, x)
    w = cp.multiply(ynorm, y)
    C = []
    high = ((a <= -2.90) & (a >= -2.95)).astype(float)
    low = ((a <= -1.875) & (a >= -1.90)).astype(float)
    hcount = high @ w
    L = low @ w
    H2 = hcount + ((high[r] * high[s]) @ z[col])
    L2 = L + ((low[r] * low[s]) @ z[col])
    HL = (high[r] * low[s]) @ z[col]
    ip = np.arange(17.0)
    if disk:
        assert c >= 1.70  # ensure the disk theorem applies
        probs = cp.Variable(17, nonneg=True)
        lprob = cp.Variable(17, nonneg=True)
        l2 = cp.Variable(17, nonneg=True)
        C += [
            cp.sum(probs) == 1.0,
            ip @ probs == hcount,
            (ip**2) @ probs == H2,
            cp.sum(lprob) == L,
            ip @ lprob == HL,
            cp.sum(l2) == L2,
        ]
        C += [
            lprob <= cp.multiply(np.where(ip < 14, n, disk), probs),
            l2 <= cp.multiply(np.where(ip < 14, n, disk), lprob),
        ]
        C += [cp.SOC(l2 / 300**2 + probs, cp.vstack([l2 / 300**2 - probs, lprob / 150]), axis=0)]
    n0 = 1 + cp.sum(w)
    C.append(n0 <= n)
    mat = sparse.csr_matrix((np.ones(len(r)), (r, col)), shape=(m, e))
    # variable size n relax or fixed
    if n == 4320 and occ:
        C.append(mat @ z / (4320 - 2) <= w)
        C.append(mat @ z / (4100 - 2) >= w)
    else:
        C.extend([n0 == n, mat @ z / (n - 2) == w])
    C.append(1 + gang(a / 4, 13)[:, 1:].T @ w >= 0)
    sig = (a[t] - a[r] * a[s] / 4) / np.sqrt(
        np.maximum(1.0e-12, (4 - a[r] ** 2 / 4) * (4 - a[s] ** 2 / 4))
    )
    P = gang(np.clip(sig, -1, 1), d, 15)
    factors = np.sqrt(ynorm)
    for j0 in range(d + 1):
        g = P[:, j0] / (factors[r] * factors[s])
        A = sparse.csr_matrix((g, (r * m + s, col)), shape=(m * m, e))
        H = cp.reshape(A @ z, (m, m), order="C") + cp.diag(y)
        if j0:
            T = H
        else:
            v = cp.reshape(cp.multiply(factors, y), (m, 1), order="C")
            T = cp.bmat([[np.ones((1, 1)), v.T], [v, H]])
        C.append(T >> 0)
    C.append((terms(-a)[0] @ w - 631.8 + 4320 - n0) >= hmin)
    if occ == 1:
        cpv = 625 / 4320 + 1.087 + 0.725 + 0.031 + 0.0000386 * 1710 - 3 - 0.62 * 4.5 / 43
        p = pp(-a, 0)
        goal = cpv + p @ w - 0.00808 * (4320 - n0)
    elif occ == 2:
        goal = (n0 - n) / 100
    else:
        goal = w @ np.array([0 if abs(z - round(z)) < 1e-6 else 1 for z in a])
    prob = cp.Problem(cp.Maximize(goal), C)
    start = time()
    try:
        val = prob.solve(
            solver="CLARABEL",
            tol_gap_abs=1.0e-7,
            tol_gap_rel=1.0e-7,
            tol_feas=1.0e-8,
            max_threads=1,
            static_regularization_constant=1e-10,
            dynamic_regularization_delta=1e-10,
            dynamic_regularization_eps=1e-16,
            max_iter=80,
            direct_solve_method="faer",
        )
    except Exception as e:
        print("bad", e, flush=True)
        return None
    print(
        "ret",
        c,
        X,
        hmin,
        mode,
        prob.status,
        val,
        n0.value,
        prob.solver_stats.num_iters,
        time() - start,
        flush=True,
    )
    if w.value is None:
        return
    if disk:
        print(
            "disk",
            disk,
            "means",
            hcount.value,
            L.value,
            "second moments",
            H2.value,
            L2.value,
            HL.value,
            flush=True,
        )
    h = terms(-a)[0] @ w.value - 631.8 + 4320 - n0.value
    ix = np.where(w.value > 1.0e-3)[0]
    print(
        "D*",
        h,
        "E",
        terms(-a)[1] @ w.value - 2160 + 4320 - n0.value,
        "D",
        terms(-a)[2] @ w.value - 19440 / 43 + 4320 - n0.value,
        "top",
        np.array([a[ix], w.value[ix]]).round(4),
        flush=True,
    )
    if pr:
        l = np.where(z.value > 0.01)[0]
        for q in l:
            if a[i[q]] >= -1 or (a[k[q]] >= -1 and a[j[q]] >= -1 and a[j[q]] + a[k[q]] < 3):
                continue
            print(np.round([a[i[q]], a[j[q]], a[k[q]], z.value[q], z.value[q] / w.value[i[q]]], 5))
    return val


if __name__ == "__main__":
    for X, H in [(3.2, 0), (3.32, 19), (3.44, 78)]:
        for mode in [0, 1, 5, 7]:
            solve(1.875, X, d=7, mode=mode, hmin=H, M=1)
