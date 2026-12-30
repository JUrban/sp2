"""Sampled costs on the two profiles with enough information about triangles."""

from pathlib import Path
import sys
import numpy as np
from itertools import combinations_with_replacement

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from profiles import ROOT, Kernel, measures
from math import comb
from scipy.special import roots_legendre


def price(d):
    x = 4 - d / 2
    return (x + 4) ** 2 * x * (x * x - 1) * (x * x - 4) / 46080


def flat_angles():
    A = np.load(ROOT / "flat/fit.npz")
    T = float(A["T"])
    c0 = 2 * 65535 * 100
    x, y, z = A["x0"].T
    r, s, t = [4 + 4 * (T - 1) * (1 - h) for h in [x, x * y, x * y * z]]
    w = c0 * A["dx0"] / (x * x * y).clip(1.0e-10)
    x, y, z = A["x1"].T
    p, q = 4 + 4 * (T - 1) * x, 4 + 4 * (T - 1) * y
    v = 4 * T + (1 - z) * (p + q + 2 * np.sqrt(p * q) - 4 * T)
    u = c0 * A["dx1"] / ((1 - x) * (1 - y)).clip(1e-10)
    return np.r_[r, s, t, p], np.r_[s, t, r, q], np.r_[t, r, s, v], np.r_[w, w, w, u]


def cyc_angles():
    f = (ROOT / "uniqueness/cyclic/data.txt").read_text().splitlines()
    a = np.array(f[1].split(), float) / 25
    b = np.array(f[2].split(), float) / 1e6
    d = float(f[0]) / 1e12
    z, h = roots_legendre(64)
    t0 = np.r_[3.2, np.sqrt(12), 4]
    l = np.diff(t0)[:, None] / 2
    x = (t0[:-1, None] + l * (z + 1)).ravel()
    t = np.r_[a, x]
    wt = np.r_[b, d * x**15 * (l * h).ravel()]
    W = np.r_[1 + np.array(f[3].split(), float) / 1e10, np.ones(len(x))]
    g = 2**14 / (np.pi * comb(14, 7))
    m = g * (1 - (1 - t * t / 8) ** 2) ** 6.5 / (d * 4 * t**14) * b[0] ** 2 * W * wt
    return 4 + 0 * t, 4 + 0 * t, t * t, m


def value(x, y, d):
    data = np.loadtxt(Path(__file__).resolve().with_name("table.txt"), skiprows=1) / 1e10
    b = [1 / 4320, 17 / 5940, 17 / 1056, 151 / 2376, 17 / 108, 5287 / 17160, 323 / 990, 323 / 2574]

    def v(x):
        return np.stack(
            [comb(4, i) * x**i * (1 - x) ** (4 - i) / (1 + x / 2) ** 4 for i in range(4)], axis=1
        )

    X, Y = v(x), v(y)
    U = 1 + (x + y) / 4 - d / 8
    q = (1 + x / 2) * (1 + y / 2)
    T = [np.ones_like(x), U]
    for k in range(1, 7):
        T.append(((14 + 2 * k) * U * T[-1] - k * q * T[-2]) / (14 + k))
    cost = 0
    for z, coeff, h in zip(T, b, data):
        A = np.zeros((4, 4))
        for (i, j), val in zip(combinations_with_replacement(range(4), 2), h):
            A[i, j] = A[j, i] = val
        cost += z * coeff * ((X @ A) * Y).sum(axis=1)
    return cost


def account():
    E = np.arange(4, 102, 2)
    k = Kernel(22)
    for name, s, b, rho in measures(E, 26):
        use = (s >= 4 - 1e-8) & (s <= 100)
        s, b = s[use], b[use]
        z = (s - 4) / 2
        f, w = k(s)
        a = (1 - z).clip(0)
        W = b @ (a * (1 - z / 2) / (1 + z / 2) ** 5)
        bonus = b @ (a * z) / 80
        ok = s < 6
        X = z[ok]
        weight = np.array([1.0, 0.2943258781, 0.1338186232, 0.1128504032])
        h = (
            sum(weight[i] * comb(4, i) * X**i * (1 - X) ** (4 - i) for i in range(4))
            / (1 + X / 2) ** 4
        )
        diag = value(X, X, np.zeros(len(X)))
        zero = (b[ok] @ h - 4320) ** 2 / 4320
        test = zero + b[ok] @ (2 * h - diag) - 4320
        print("degree zero", zero, "signed matrix cost required", test)
        print(
            name,
            "W",
            W,
            "bonus",
            bonus,
            "G tail",
            b[s >= 6] @ w[s >= 6],
            "W minus G",
            W - b[s < 6] @ w[s < 6],
        )
        for low in [6, 10]:
            ok = (s > low) & (s < low + 2)
            print("pair", low, b[ok] @ price(s[ok]), -b[ok] @ w[ok])
        if name not in ("cyclic", "flat"):
            continue
        r, t, d, wt = flat_angles() if name == "flat" else cyc_angles()
        l = ((6 - r) / 2).clip(0) * ((6 - t) / 2).clip(0)
        ok = l > 0
        exact = wt[ok] * value((r[ok] - 4) / 2, (t[ok] - 4) / 2, d[ok])
        print("signed matrix cost", exact.sum())
        for low, high in [(4, 6), (6, 8), (8, 10), (10, 12), (12, 25)]:
            region = (d[ok] >= low - 1e-10) & (d[ok] < high - 1e-10)
            print("signed from", low, exact[region].sum())
        print("ordered", wt @ l, "min", ((a @ b) ** 2 - b @ (a * a)))
        for low in [6, 10]:
            ok = (d > low + 1e-10) & (d < low + 2 - 1e-10) & (l > 0)
            p = wt[ok] * price(d[ok]) * l[ok]
            print("triangles", low, p.sum())
            for j in np.argsort(-p)[:5]:
                print(np.round([r[ok][j], t[ok][j], d[ok][j], p[j], wt[ok][j]], 5))


if __name__ == "__main__":
    account()
