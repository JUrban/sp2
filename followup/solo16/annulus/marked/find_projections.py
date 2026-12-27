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
gap = 0.055


def gen(r, w=141):
    s = sqrt(r)
    m = sqrt(16 - r)
    A = [(0, 0), (0, -1), (-1, 1), (-1, 2)]
    if r >= 0.25:
        A.append((0, 1))
    if r >= 1:
        A.extend([(0, 2), (1, 1), (-1, -1)])
    ar = [np.array(A)]
    for j in range(3):
        v = j * (4 - r / 2) / 4
        U = s * m / 4 * sqrt(4 - j * j / 4)
        l = -v - U
        h = min(-2 + gap, -v + U)
        if l >= h:
            continue
        x = np.linspace(l, h, w)
        ar.append(np.c_[x, x * 0 + j])
    assert 2 * sqrt(r) < 3 - gap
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
        # On 0<=s<=.45 only (-1,1), (0,0), and a pair
        # including a 2 can occur, up to exchange.
        B.append(f(np.array([0]), np.array([2 / m])))
        p = np.linspace(-2.0, 2.0, w)
        B.append(f(p, (h * p - 4) / m))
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
    for lo, hi in [(0.0, 0.25), (0.25, 0.45)]:
        row, v = tiny(lo, hi, w=241, tol=0.001, pr=True)
        data.append(row)
    caps = [
        315,
        320,
        325,
        330,
        332,
        335,
        338,
        340,
        342,
        344,
        346,
        347,
        348,
        350,
        352,
        354,
        356,
        358,
        360,
        362,
        364,
        369,
        375,
        380,
        385,
        390,
    ]
    for x, y in zip(caps, caps[1:]):
        hi, lo = (400 - x) * 0.02, (400 - y) * 0.02
        coeff, score = poly(hi, lo, w=321, tol=0.0002, pr=False)
        pair = [
            sum(h * (r / 2) ** i * (8 - r / 2) ** j for (i, j), h in zip(circ(6), coeff))
            for r in np.linspace(lo, hi, 13)
        ]
        print(x, y, round(score, 4), round(max(pair), 5), flush=True)
        data.append(coeff)
    Path("projections.json").write_text(
        json.dumps(np.rint(np.array(data) * 1.0e10).astype(int).tolist()) + "\n"
    )


if __name__ == "__main__":
    generate()
