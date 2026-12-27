"""Numerical search for simultaneous projection tests. All output is checked separately."""

from math import sqrt
import numpy as np
from pathlib import Path
import json
import cvxpy as cp
from functools import lru_cache
import sys
import scipy.linalg as la
from math import comb
from scipy.special import poch


def circ(d=6):
    return [(k - 2 * i, 2 * i) for k in range(d + 1) for i in range(k // 2 + 1)]


def mom(a, b):
    if a % 2 or b % 2:
        return 0.0
    return 4 ** ((a + b) // 2) * poch(0.5, a // 2) * poch(0.5, b // 2) / poch(8, (a + b) // 2)


@lru_cache(None)
def build(d=6):
    ij = circ(d)
    m = np.array([[mom(a + c, g + h) for c, h in ij] for a, g in ij])
    L = la.cholesky(m, lower=True)
    s = np.array(
        [
            sqrt(b[a + h] / (comb(a + h + 15, 15) - (comb(a + h + 13, 15) if a + h > 1 else 0)))
            for a, h in ij
        ]
    )
    T = la.inv(L).T * s[None, :]
    return np.array(ij), T


def moments():
    t = np.linspace(-4, 4, 7)
    a = t / 4
    z = [np.ones(7), a]
    for j in range(1, 6):
        z.append(((2 * j + 14) * a * z[-1] - j * z[-2]) / (j + 14))
    return np.linalg.solve(np.asarray(z).T, 0.75 * (t + 2.83) * t * (t * t - 1) * (t * t - 4))


b = moments()


def gen(r, w=141):
    s = sqrt(r)
    m = sqrt(16 - r)
    A = [(0, 0)]
    if r >= 0.25:
        A.append((0, 1))
    if r >= 1:
        A.extend([(0, 2), (1, 1)])
    ar = [np.array(A)]
    for j in range(3):
        v = j * (4 - r / 2) / 4
        U = s * m / 4 * sqrt(4 - j * j / 4)
        l = -v - U
        h = min(-1, -v + U)
        if l >= h:
            continue
        x = np.linspace(l, h, w)
        ar.append(np.c_[x, x * 0 + j])
    if r >= 1.0:
        w1 = max(10, int(np.sqrt(w * 2.0)))
        x, y = np.meshgrid(np.linspace(0, 1, w1), np.linspace(0, 1, w1))
        x, y = x.ravel(), y.ravel()
        ar.append(np.c_[-1 - (s - 1) * x * (1 + y), -1 - (s - 1) * x * (1 - y)])
    return np.vstack(ar).T


def poly(hi, lo=None, N=4010, w=121, tol=1.0e-5, pr=False):
    if lo is None:
        lo = hi * 0.9
    ij, T = build()
    I = la.inv(T)
    cv = (hi + lo) / 2
    a, b0 = gen(hi, w)

    def mon(z, y):
        return z[:, None] ** ij[None, :, 0] * y[:, None] ** ij[None, :, 1]

    def f(z, y):
        return mon(z, y) @ T

    B = f((a + b0) / sqrt(cv), (a - b0) / sqrt(16 - cv))
    c = cp.Variable(T.shape[1])
    v = cp.Variable()
    C = [B @ c <= -tol]
    L = []
    for r in np.linspace(lo, hi, 4):
        scale = (r / cv) ** (ij[:, 0] / 2) * ((16 - r) / (16 - cv)) ** (ij[:, 1] / 2)
        M = I @ (scale[:, None] * T)
        P = f(np.array([r / 2 / sqrt(cv)]), np.array([(16 - r) / 2 / sqrt(16 - cv)]))[0]
        C.extend([N * (M[0] @ c) - 2 * P @ c >= v, cp.norm(M[1:] @ c) <= 1])
        L.append((M, P))
    p = cp.Problem(cp.Maximize(v), C)
    p.solve(
        solver="CLARABEL", max_threads=1, tol_gap_abs=1.0e-7, tol_gap_rel=1.0e-7, tol_feas=1.0e-9
    )
    if c.value is None:
        return -1, None
    vals = []
    for M, P in L:
        val = M @ c.value
        vals.append((N * val[0] - 2 * P @ c.value) ** 2 / N / (val[1:] @ val[1:]))
    coeff = T @ c.value / (cv ** (ij[:, 0] / 2) * (16 - cv) ** (ij[:, 1] / 2))
    if pr:
        print(
            round(lo, 4),
            round(hi, 4),
            round(v.value**2 / N, 6),
            np.round(vals, 4),
            np.max(B @ c.value),
            flush=True,
        )
    return coeff, min(vals)


def tiny(s, t, N=4010, w=81, tol=1.0e-5, d=6, pr=False):
    # sigma = sqrt r in [s,t]. Uniform normalized polynomial.
    ij, T = build(d)
    C = []
    z = cp.Variable(T.shape[1])

    def f(x, y):
        return x[:, None] ** ij[None, :, 0] * y[:, None] ** ij[None, :, 1] @ T

    B = [f(np.array([0]), np.array([0]))]
    for h in np.linspace(s, t, 7):
        a = h * h
        m = sqrt(16 - a)
        if h >= 0.5:
            B.append(f(np.array([1 / h]), np.array([1 / m])))
        for j in [0, 1, 2]:
            left = -2
            right = 2.0
            if j == 0:
                if h < 0.5:
                    continue
                right = -1 / h
            if j == 1:
                right = 0.0
            p = np.linspace(left, right, w)
            y = (h * p - 2 * j) / m
            B.append(f(p, y))
    B = np.vstack(B)
    C.append(B @ z <= -tol)
    C.append(cp.norm(z[1:]) <= 1)
    p = cp.Problem(cp.Maximize(z[0]), C)
    p.solve(
        solver="CLARABEL", max_threads=1, tol_gap_abs=1.0e-9, tol_gap_rel=1.0e-8, tol_feas=1.0e-9
    )
    if z.value is None:
        return -1, None
    v = z.value
    if pr:
        print("tiny", s, t, round(N * v[0] ** 2, 4), np.max(B @ v), flush=True)
    return T @ v, N * v[0] ** 2


def generate():
    data = []
    for lo, hi in [(0, 0.25), (0.25, 0.5), (0.50, 0.64)]:
        row, v = tiny(lo, hi, w=241, tol=0.001, pr=True)
        data.append(row)
    caps = [1.48, 1.4, 1.36, 1.30, 1.2, 1.06, 1.0, 0.90, 0.80, 0.75, 0.6, 0.4]
    for hi, lo in zip(caps, caps[1:]):
        row, v = poly(hi, lo, w=300, N=4010, tol=0.00025, pr=True)
        data.append(row)
    Path("projections.json").write_text(
        json.dumps(np.rint(np.array(data) * 1.0e10).astype(int).tolist()) + "\n"
    )


if __name__ == "__main__":
    generate()
