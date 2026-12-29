"""Numerical search. Write JSON to stdout. Only audit.py certifies an input."""

import sys, json
import numpy as np
from numpy import pi
from scipy.special import roots_legendre
from scipy.optimize import linprog


def panels(intervals, n):
    t, w = roots_legendre(n)
    d = np.diff(intervals)[:, None] / 2
    return (intervals[:-1, None] + d * (t + 1)).ravel(), (d * w).ravel()


def J(n, t):
    return t ** (-8) * np.exp(-pi * n[..., None] / t)


class Model:
    def __init__(self):
        self.a = 1.6
        self.gamma = 0.25
        self.t = np.array([0.9, 1, 1.15, 1.32, 1.7, 2.0, 2.5, 3.8], complex)

    def spec(self, s):
        u = s - 1
        p = np.exp(-pi * self.a * s)
        A = np.c_[p * u**2, p * u**2 * s, p * s**2, p * s**2 * u]
        q = 4 * (pi * s * u) ** 2
        B = np.exp(-pi * s[:, None] * self.t).real
        tail = -4 * pi * (s * (1 - s)) ** 2 * np.exp(-pi * self.a * s) / (s + self.gamma)
        return np.c_[A, tail, q[:, None] * B]

    def space(self, n):
        n = np.asarray(n)
        a = self.a
        u, w = roots_legendre(64)
        u += 1
        z = a + 1j * u
        c = (u - 2) * 1j
        e = np.exp(pi * c)
        W = (0.5j * w)[:, None] * np.c_[c, np.ones(len(c)) / pi, c * e, e / pi]
        A = (J(n, z) @ W).real
        c = self.gamma
        L = (J(n, z) @ (2j * w * np.exp(-pi * c * (z - 2j - a)))).real
        v, d = panels(a + np.array([0.0, 0.5, 1.5, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0, 256.0]), 24)
        L += 4 * np.sin(pi * c) ** 2 * (J(n, v) @ (d * np.exp(-pi * c * (v - a))))
        t = self.t
        B = (2 * J(n, t) - J(n, t - 2j) - J(n, t + 2j)).real
        return np.c_[A, -L, B]


def floorU(s, w, m=24):
    L = np.log(16.0)
    v = np.zeros(len(s))
    for k, A, B in [
        (0, 2, -2 * L - 2 * w + 7.0 / 16 * (1 - 2 * w / 3)),
        (1, (1 - 2 * w / 3) / 16, -((1 - w) * (L + 2) + w * (L + 3) / 3) / 16),
    ]:
        u = s - k
        v += 0.5 * (s - (1 - k)) ** 2 * np.exp(-2 * pi * u) * (A + (2 * pi * A + B) * u)
    t = np.arange(m / 2.0, 2 * m) / m
    q = np.exp(-pi * t)
    b = ((1 - 2 * q) / (1 + 2 * q / (1 - q**3))) ** 4
    tau = -np.log1p(-b)
    g = ((2 / b - 1) * tau - 2) / (16 * q)
    h = ((6 / b**2 - 6 / b + 1) * tau - 6 / b + 3) / (48 * q)
    v += (
        pi
        / 2
        * s**2
        * (1 - s) ** 2
        * (np.exp(-pi * np.outer(s, t + 0.5 / m)) @ ((1 - w) * g + w * h))
        / m
    )
    return v


def target(
    m,
    R,
    w,
    N,
    decay=1.0,
    steps=80,
    div=1.0,
    cap=1.0e4,
    eps=1.0e-6,
    reg=1.0e-6,
    scale=1.0e-5,
    nmax=150.0,
):
    s = np.r_[
        np.geomspace(0.00001, 0.03, 10)[:-1],
        np.linspace(0.03, 4.0, int(180 * div)),
        np.geomspace(4.05, 40, int(60 * div)),
    ]
    s = np.unique(np.r_[s, 1.0])
    n = np.r_[np.arange(R, 24.0, 0.08 / div), np.arange(24, nmax, 0.14 / div)]
    U = floorU(s, w, steps)
    A = m.spec(s) / U[:, None]
    ag = np.minimum(s, 1.0)
    B = m.space(n) / (scale * (5 / n) ** 7 * np.exp(np.minimum(5 - n, 0) * 0.19))[:, None]
    L = A / np.minimum(1, abs(A).max(axis=1))[:, None]
    # lower bound on Z at mids, upper 1+rho alpha always
    M = np.vstack([L, -A / ag[:, None], -B])
    d = np.r_[np.full(len(s), eps), -1 / ag, np.full(len(n), 0.00014)]
    h = np.r_[np.zeros(len(s)), np.ones(len(s)), np.zeros(len(n))]
    scale = np.maximum(
        1, np.maximum(0.001 * abs(M[len(s) : 2 * len(s)]).max(axis=0), abs(B).max(axis=0))
    )
    # scale based on exterior and spectral column maxima
    coeff = 1 / np.maximum(1, scale / 50)
    r = np.linspace(4, R, 81)[:-1]
    Z0 = m.space(np.array([0.0]))[0, :]
    phi = (R - r) / (R - 4) * np.exp(-decay * (r - 4))
    Q = -16 * N * m.space(r) - 16 * phi[:, None] * Z0
    M = np.vstack([M, Q])
    d = np.r_[d, -phi + 1.0e-5]
    h = np.r_[h, phi * 0.4 + 0.002]
    b = M[:, 0] - d
    mat = M[:, 1:] * coeff[1:]
    I = np.eye(mat.shape[1])
    c = np.r_[reg * np.ones(2 * len(I)), 1.0]
    V = np.c_[mat, -mat, h]
    norm = np.maximum(1.0, np.max(abs(V), axis=1) * 0.003)
    z = linprog(
        c,
        A_ub=-V / norm[:, None],
        b_ub=b / norm,
        bounds=[(0, cap)] * 2 * len(I) + [(-0.99, 300.0)],
        options={
            "threads": 1,
            "primal_feasibility_tolerance": 1.0e-9,
            "dual_feasibility_tolerance": 1.0e-9,
        },
    )
    if not z.success:
        raise RuntimeError(z.message)
    x = np.r_[1.0, (z.x[: len(I)] - z.x[len(I) : -1]) * coeff[1:]]
    print(f"R {R:.3f} N {N} objective {z.fun:.8f} slack {-z.x[-1]:.7f}", file=sys.stderr)
    return x


if __name__ == "__main__":
    out = []
    for A, B, N in [
        (5125, 0, 3000),
        (5300, 1, 3300),
        (5600, 2, 3800),
        (6000, 2, 4220),
        (6125, 2, 4320),
    ]:
        x = target(Model(), A / 1000.0, B / 2.0, N, decay=1.5, div=2, reg=0.0004, cap=6)
        y = [round(1.0e13 * j) for j in x[1:]]
        out.append(dict(R=A, k=B, N=N, p=y))
    print(json.dumps(out, indent=2))
