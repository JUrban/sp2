"""Reoptimize with chord payments or sampled angular distributions. Numerical only."""

from pathlib import Path
import numpy as np
from math import comb
from scipy.special import eval_gegenbauer, roots_legendre
from scipy.optimize import linprog
import sys

here = Path(__file__).resolve().parents[1] / "search"
sys.path.insert(0, str(here))
from optimize import rho, Va, solve


def cuts(T, shift, extra, physical, za, a, n, relation, offset):
    ka = len(a)
    simple = sys.argv[1] == "interval"

    def count(a1, a2, include=True):
        grid, wt = roots_legendre(64)
        span = (a2 - a1) / 4
        r = a1 / 4 + (grid + 1) * (span / 2)
        wt *= span * 4 * Va * rho * r**7
        row = wt @ physical(np.sqrt(r))
        y2 = np.round(4 * za**2, 10)
        keep = (a1 <= y2) & (y2 <= a2) if include else (a1 < y2) & (y2 < a2)
        row[2 * n : 2 * n + ka] += a * keep
        return row, sum(wt)

    from scipy.optimize import minimize_scalar

    def charge(e, ap, bp):
        h = 12.25 / (8 + 2 * e) - 1
        z = 1 - 2 / (4 + e)

        def poly(t):
            return (t + 1) * (t + h) * (t + 0.2) * (t - z) * (t - ap) ** 2 * (t - bp) ** 2

        grid, wt = roots_legendre(64)
        # Exact spherical normalization with Gauss-Jacobi.
        from scipy.special import roots_jacobi

        x0, w0 = roots_jacobi(14, 6.5, 6.5)
        v = w0 @ poly(x0) / w0.sum()
        d0 = poly(1) / v
        peak = minimize_scalar(
            lambda t: -poly(t), method="bounded", bounds=(-h, -0.2), options=dict(xatol=1.0e-13)
        ).x

        def k(d):
            t = np.clip(peak, 1 - d / 8, 1 - d / (8 + 2 * e))
            m = np.floor(8 / np.maximum(d - 8 - 4 * e, 0.01) + 1e-8)
            return np.where((d > 9.6) & (d < 12.25), np.maximum(0, poly(t) / v) * m, 0.0)

        points = np.unique(
            np.clip(
                np.r_[
                    9.6,
                    12.25,
                    8 + 4 * e + 8 / np.arange(1, 6),
                    [8 * (1 - peak), (8 + 2 * e) * (1 - peak)],
                ],
                9.6,
                12.25,
            )
        )
        span = np.diff(points) / 4
        r = (points[:-1, None] / 4 + span[:, None] * (grid + 1) / 2).ravel()
        wt = np.outer(span, wt).ravel() * 4 * Va * rho * r**7 * k(4 * r)
        row = wt @ physical(np.sqrt(r))
        row[2 * n : 2 * n + ka] += a * k(4 * za**2)
        return row, sum(wt), d0

    for j, (epsilon, D0, K0) in enumerate([(0, 5152, 28), (0.01, 5580, 29), (0.025, 6370, 30)]):
        if simple:
            m, m0 = count(9.6, 12.25, False)
        else:
            m, m0, D0 = charge(epsilon, *[(0.2925, 0.115), (0.28, 0.125), (0.28, 0.11)][j])
        extra.append((m, m0, 0))
        p0, c0 = count(4, 4 + epsilon)
        extra.append((p0, c0, 0))
        for tau in [5700, 6000, 6200, 6400, 6600, 6800, 7000]:
            r0 = (D0 - 2 * tau) / (K0 if simple else 1)
            cost = tau * tau / (K0 if simple else 1)
            f = m + r0 * p0
            f[-1] += cost * offset / relation
            if j < int(sys.argv[2]):
                unit = 12000 if simple else 1000000
                T = np.vstack([T, f / unit])
                shift = np.r_[
                    shift,
                    (m0 + r0 * c0 + cost * rho / relation - (600 if simple else 20000)) / unit,
                ]
    return T, shift


def Z(t, n=40, d=16):
    return np.column_stack(
        [eval_gegenbauer(j, (d - 2) / 2.0, t) / comb(j + d - 3, j) for j in range(1, n + 1)]
    )


def upper(y, n=18, d=15):
    if y > 8:
        return np.floor(1 + (16 - y) / (y - 8) + 1e-10)
    if y == 8:
        return 2 * d
    z = 1 - 8.0 / (16 - y)
    B = Z(np.linspace(-1, z, 601), n, d)
    sol = linprog(np.ones(n), B, -np.ones(len(B)), options=dict(threads=1))
    return 1 + sol.fun


def cap(y):
    t = np.arange(4.0, 8.001, 0.05)
    k = np.array([upper(u) for u in t])
    c = np.interp(y, t, k)
    xx = y > 8
    c[xx] = np.floor(1 + (16 - y[xx]) / (y[xx] - 8) + 1e-10)
    return c


def sphere(T, shift, V, bd, za, a, n, relation, offset):
    tau = int(sys.argv[2])
    # Keep the contact mass at the chosen target, up to 1 after thinning.
    pA = np.zeros_like(V[0])
    pA[2 * n] = a[0] / 6800
    pA[-1] = -offset * tau / (6800 * relation)
    T = np.vstack([T, pA, -pA])
    shift = np.r_[shift, (-tau * rho / relation + 0.3) / 6800, (tau * rho / relation + 0.3) / 6800]
    ix = np.flatnonzero(za < 2.00001)
    y0 = 4 * za[ix] ** 2
    m0 = np.minimum(577.0, cap(y0))
    L = len(ix)
    m0[0] = 512
    L0 = len(bd)
    f = np.zeros(L0 + L)
    f[L0 - 1] = -1
    V = np.pad(V, ((0, 0), (0, L)))
    T = np.pad(T, ((0, 0), (0, L)))
    Z0 = Z(1 - y0 / 8, 36)
    low = np.zeros((37 + L, L0 + L))
    low[0, 2 * n] = -a[0] / 7000
    low[0, L0:] = 1
    low[1:37, 2 * n] = a[0] * (0.9995) / 7000
    low[1:37, L0:] = Z0.T * (tau - 1)
    for k, j in enumerate(ix):
        low[37 + k, 2 * n + j] = m0[k] * a[j] / ((tau - 1) * 7000)
        low[37 + k, L0 + k] = -1
    low[37:] /= np.maximum(1.0, np.max(np.abs(low[37:]), axis=1))[:, None]
    T = np.vstack([T, low])
    shift = np.r_[shift, np.zeros(len(low))]
    bd.extend([(0.0, 5.0)] * L)
    return f, T, shift, V, bd


if __name__ == "__main__":
    assert sys.argv[1] in ("interval", "price", "sphere")
    grid = np.load(here / "seed.npz")
    solve(
        n=75,
        slack=0.012,
        record=sys.argv[3],
        cuts=cuts if sys.argv[1] != "sphere" else None,
        extend=sphere if sys.argv[1] == "sphere" else None,
        power=[(2, 4, 7150), (1.8, 4, 7100)],
        offset=0.003,
        kgap=0.6,
        relation=0.09488,
        contact=8500,
        ystep=np.unique(
            np.r_[
                grid["za"],
                np.arange(141, 196) * 0.01,
                np.round(np.sqrt(np.arange(9.5, 12.5, 0.025) / 4), 6),
            ]
        )
        if len(sys.argv) > 4
        else grid["za"],
        spectral=grid["t"],
    )
