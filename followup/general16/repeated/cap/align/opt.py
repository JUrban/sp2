"""Explore the all-eight case with seven as the only odd squared chord."""

from pathlib import Path
import numpy as np
from scipy import sparse
import scipy.optimize as so
import json
import sys
import os

S = Path(__file__).resolve().parents[3] / "defect/interpolate/full/even/quad/reverse/rank/sums"
sys.path.insert(0, str(S))
import levels as s


def profiles():
    b = {
        t: K for (K, _), t in zip(json.loads((S / "caps.json").read_text()), s.tests(), strict=True)
    }
    return [(d, float(l), float(h), k, m) for d, l, h, k, m in s.types(b)]


def solve(w, steps=100, pick=None):
    rows = profiles()
    # Ignore competition between unit vectors. Use all previous capacities.
    if pick:
        rows = pick(rows, w)
    # zero is all isolated sites (conservative)
    T = np.array([(0, 0, 0, 9999, 0)] + rows)
    d, l, h, K, M = T.T
    z = len(T)
    a = np.ones(z)
    a[0] = 0
    i, j = np.where(np.triu((d[:, None] + d <= 15) & (4 * h[:, None] * h >= 1.0)))
    p = len(i)
    f = np.where(i == j, 1.0, 2.0)
    b = np.arange(p)

    def mapA(ids, t):
        return sparse.csr_matrix((t, (ids, b)), shape=(z, p))

    A = mapA(i, f / 2) + mapA(j, f / 2)
    L = [sparse.hstack([-sparse.diags(M), A])]
    rhs = [np.zeros(z)]
    V = np.minimum(w * w / 2, 2.0 ** (15 - d))
    L.append(
        sparse.hstack(
            [
                -sparse.diags(V),
                mapA(i, f / 2 / np.minimum(M[i], K[j])) + mapA(j, f / 2 / np.minimum(M[j], K[i])),
            ]
        )
    )
    rhs.append(np.zeros(z))
    t = np.ones(z)
    n0 = 4320

    def add(x, y, h):
        # x.y * n+d >=h
        q = np.broadcast_to(y, (p,))
        u = np.broadcast_to(x, (z,))
        c = max(np.max(np.abs(u)), abs(h) / n0, 1e-10)
        L.append(sparse.csr_matrix(np.r_[-u / c, -f * q / c][None, :]))
        rhs.append(np.array([-h / c]))

    add(1, 0, n0)
    add(-1, 0, -4554)
    add(-d / K, 0, -16 * (w - 1))
    add(-1.0, 1.0 / (512.0 / 3), 0)
    add(151552 / 334, -1, 0)
    beta = w / (w - 1)

    def cutF(v, q, dg, cf, cs, sign=1, rhs=0):
        e = dg * v * v - 2 * sign * cs * q * v
        add(e, cf * v[i] * v[j], -sign * cs * q * q + rhs)

    cutF(a, 4000, w * K, 2, beta)
    for r in [0, 0.03, 0.15, 0.4, 0.7, 1.0, 1.4, 2.0, 4.0, 8.0, 12.0]:
        u = a / (w * K + 2 * r * M)
        cutF(u, 1 / beta, w * K, 2, beta)
    add(-a / (w * K + 2 * M), 0, -1 / beta)
    # average over saturated cap moment constraints
    # optimize the affine offset cost in the previous class equations
    for theta in [0.005, 0.01, 0.02, 0.03, 0.05, 0.07, 0.1, 0.2, 0.3, 0.5, 1.0]:
        g = np.minimum(theta, np.divide(1, K * l, out=a.copy(), where=l > 0))
        v = K * l * g
        add(-(d + 2 * v - v * v) / K, g[i] * g[j] / (2 * w), -16 * (w - 1))

    cutF(t, n0, t * 5040, 315 / 64, 4 / 3)
    cutF(t, n0, t * 89040 / 13, -17535 / 1664, 56 / 117)

    def level(v):
        return v @ x

    def eig(dg, cf, cs, base=t, options=1):
        m = np.diag(dg * x) + cf * Y - cs * np.outer(x * base, x * base)
        r = np.where(base * x > 1.0e-6)[0]
        if not len(r):
            return False
        den = np.sqrt(x[r] * np.maximum(np.absolute(dg[r]), 1.0))
        val, U = np.linalg.eigh(m[r][:, r] / den[:, None] / den[None, :])
        addcut = False
        for k in range(min(options, len(val))):
            if val[k] > -1e-7:
                break
            v = base * 0.0
            v[r] = U[:, k] / den
            q = level(v)
            if abs(q) > 1.0e-10 and cs > 0:
                v[base * x <= 1.0e-6] = q * cs / np.maximum(dg[base * x <= 1.0e-6], 1.0)
                v *= base
                # tangent q at old values
            cutF(v, q, dg, cf, cs)
            addcut = True
        return addcut

    obj = np.r_[-t, np.zeros(p)]
    for it in range(steps):
        res = so.linprog(
            obj,
            sparse.vstack(L, format="csr"),
            np.concatenate(rhs),
            options={"primal_feasibility_tolerance": 1.0e-7, "threads": 1},
        )
        if not res.success:
            print("step", it, res.message, flush=True)
            return
        x = res.x[:z]
        y = res.x[z:]
        Y = np.zeros((z, z))
        Y[i, j] = Y[j, i] = y
        m = Y.sum()
        if it % 10 == 0 or it == steps - 1:
            print(
                "step", it, "W", w, "N", -res.fun, "active", a @ x, "avgB", m / x.sum(), flush=True
            )
        changed = False
        wdg = w * K
        # Walsh constraints, constant across each label
        changed |= eig(wdg, 2, beta, a)
        # Weighted all-site LP constraints
        changed |= eig(t * 5040, 315 / 64, 4 / 3)
        changed |= eig(t * 89040 / 13, -17535 / 1664, 56 / 117)
        # J with the maximal eigenvalue 8 removed
        changed |= eig(t * 1680, 45 / 32, 1920 / 4554)
        # weighted class rank
        if not changed:
            break
    for r in np.where(x > 1.0e-5)[0]:
        print(
            "%3d  d %2d h %5.2f sites %9.3f k<=%d   m %.3f/%d"
            % (r, d[r], h[r], x[r], K[r], Y[r].sum() / x[r], M[r])
        )
    return T, x, Y


if __name__ == "__main__":
    solve(*map(int, sys.argv[1:]))
