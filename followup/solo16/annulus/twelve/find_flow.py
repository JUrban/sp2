"""Find a two-sided reflection estimate below squared radius sixteen.
Floating point discovery only. The arithmetic tests use the printed table.
"""

import cvxpy as cp
from math import comb, ceil, pi
import json
from pathlib import Path
import numpy as np
from mpmath import mp
import warnings

warnings.filterwarnings("ignore")
mp.dps = 90
rec = json.loads((Path(__file__).resolve().parents[1] / "coefficients.json").read_text())
aa = rec["a_1000"] / 1000
W0 = np.array(rec["W_10000"]) * 1e-4


def gang(t, k):
    t = np.asarray(t)
    z = [np.ones_like(t), t]
    for i in range(1, k):
        z.append(((2 * i + 14) * t * z[-1] - i * z[-2]) / (i + 14))
    return np.stack(z, axis=-1)


Z = gang(np.linspace(-1.0, 1.0, 8), 7)


def fr(t):
    return 3 / 172 * (t + 3) * (t + 40) * t * (t * t - 1) * (t * t - 4)


b = np.linalg.solve(Z, fr(np.linspace(-4, 4, 8)))
g = gang(np.sqrt(5 / 6), 7)
h = np.array([comb(i + 15, 15) - comb(i + 13, 15) for i in range(1, 8)])
ck = 1 / np.sqrt(h * b[1:]) / g[1:]


def H(a):
    return 2.5e6 * a ** (-3.75) * np.exp(-5.44 * np.sqrt(a))


def W(z):
    return np.polyval(W0[::-1], np.maximum(0, z - aa))


def kernels(t):
    t = mp.mpf(t)
    low = t < 0.5
    p = mp.exp(-mp.pi * (1 / (4 * t) if low else t))
    b = (1 + sum(2 * (1j * p) ** (n * n) for n in range(1, 11))) ** 4
    u, v = b.real, b.imag
    alpha = mp.arg(b)
    if low:
        z = 64 * t**6 * (v - u * alpha) / (v * v * (u * u + v * v))
    else:
        alpha = mp.pi - alpha
        z = (v + u * alpha) / (v * v * (u * u + v * v))
    x = -1 / (4 * mp.sin(alpha) ** 2)
    y = -mp.sin(alpha) / (2 * (mp.sin(alpha) - alpha * mp.cos(alpha)))
    e1 = x + mp.mpf(1) / 10 - y / 6
    e2 = x * x + 2 * x / 9 + mp.mpf(1) / 126 - y * (x / 6 + mp.mpf(11) / 540)
    return float(-z * e1 * 2**15 / mp.pi), float(z * e2 * 2**23 / mp.pi)


def samples():
    t, w = np.polynomial.legendre.leggauss(48)
    bds = np.array([0.04, 0.125, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0])
    a = bds[:-1, None]
    b = bds[1:, None]
    u = ((a + b + (b - a) * t) / 2).ravel()
    v = ((b - a) * w / 2).ravel()
    Y = np.array([kernels(float(x)) for x in u])
    return u, Y * v[:, None]


nodes, values = samples()


def aux(s, r):
    a, b = (np.exp(-np.pi * s[:, None] * nodes) @ values).T
    return (r * a - b) * np.sin(np.pi * s / 2)


def price(l, h):
    s = np.linspace(l, h, 1001)
    return int(ceil(max(aux(s, 0.71) / H(s)) * 1000 + 27)) / 1000



aa0 = 0.55
rho = 0.71
upper = np.array([0.000024, 0.00018, 0.00095, 0.004])
K = 3.0


def blich(d, R=3.45):
    a = (2 - (R - d) ** 2) / (2 * R * d)
    m = 6.5
    u = 1
    j = 0
    for k in range(4):
        j += u * a**k / ((m + 1 + k) * (m + 2 + k))
        u *= -(m - k) / (2 * (1 + k))
    return 2 ** (14 + m) / (pi * comb(14, 7)) * d * R * a ** (m + 2) * j


def zshell(s, m):
    return (s + 4 - m) / (2 * np.sqrt(s))


def shell(n, z, m, fac=aa0):
    b = n + 16 - 4 * z * np.sqrt(n)
    return fac * W((b + 4 - m) / (2 * np.sqrt(b))) * H(b) / H(n)


def optimize(
    a,
    r,
    pad=0.012,
    em=0.012,
    k=K,
    fac=aa0,
    rho=rho,
    up=upper,
    q=2.3e-6,
    fixed=0.35,
    pr=False,
    limit=False,
):
    # a,b range in [14,16]
    A = [(a, r), (28 - r, 28 - a)]
    z = np.linspace(0, 1, 16)
    C = []
    scale = np.r_[1, 1 / ck]
    x = cp.Variable((2, 8))
    p = cp.multiply(x, scale)
    t = cp.Variable()
    M = cp.Variable(2)
    Psum = 0
    for i, (l, h) in enumerate(A):
        s = np.linspace(l, h, 17)
        F = price(l, h)
        E = max(H(s) / blich(np.sqrt(s)))
        J = gang(np.linspace(-1, zshell(h, 12) / 2, 301), 7)
        C.extend(
            [
                J @ p[i] <= -fixed - pad,
                p[i, 0] <= 300 / E,
                p[i, 0] >= F + em + (E / (4 * k * 4320)) * cp.sum_squares(x[i, 1:]),
            ]
        )
        for m in [12, 14]:
            v = zshell(s, m)
            G = max(shell(s, v, m, fac))
            C.append(gang(v / 2, 7) @ p[i] <= -G * 1.005 - pad)
        for j, m in enumerate([10, 8, 6, 4]):
            v = zshell(s, m)
            J = gang(v / 2, 7)
            C.append(cp.abs(J @ p[i]) * H(l) / up[j] <= 0.985)
            if j == 0:
                for H0 in [H(l), H(h)]:
                    C.append((J @ p[i]) * H0 * 1e6 <= M[i])
            if j > 0:
                Psum += cp.sum(cp.abs(J @ p[i])) * H(l) / up[j] / len(s)
        Psum += cp.sum_squares(x[i, 1:]) * 0.1
    C.extend([cp.sum(M) * 0.5 <= t, t >= 0.1])
    if limit:
        C.append(t <= 1.0e6 * q)
    obj = t + 0.02 * Psum
    sol = cp.Problem(cp.Minimize(obj), C)
    sol.solve(
        solver="CLARABEL", tol_gap_abs=1.0e-7, tol_gap_rel=1.0e-7, tol_feas=1.0e-9, max_iter=400
    )
    if p.value is None:
        print("FAILED", a, r, sol.status)
        return
    if pr:
        print("a %.4f, %.4f, avg %.3f top %.3f %.3f" % (a, r, t.value, *M.value))
        for j, (l, h) in enumerate(A):
            P = p.value[j]
            hi = H(l) * gang(zshell(h, np.array([10, 8, 6, 4])) / 2, 7) @ P / up
            print("   p0 %.3f norm %.3f" % (P[0], np.linalg.norm(x.value[j, 1:])), np.round(hi, 3))
    return p.value, t.value, M.value


def run():
    M = [0, 1, 2, 3, 4, 6, 8, 10, 12, 16, 24, 32, 40, 48, 56, 64]
    rows = []
    for a, h in zip(M, M[1:]):
        p, t, charges = optimize(14 + a / 32, 14 + h / 32, pad=0.018, em=0.024, pr=True)
        for j, key in enumerate([1, -1]):
            l, r = (14 + a / 32, 14 + h / 32) if j == 0 else (14 - h / 32, 14 - a / 32)
            first = int(round(price(l, r) * 1000))
            top = ceil(float(charges[j]) * 1000 + 20)
            rows.append(
                [round(l * 32), round(r * 32), first, top]
                + np.rint(p[j] * 1.0e4).astype(int).tolist()
            )
    return rows


if __name__ == "__main__":
    print(json.dumps(run()))
