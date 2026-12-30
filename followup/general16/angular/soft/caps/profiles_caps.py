"""Sampled costs on the two profiles with enough information about triangles."""

from pathlib import Path
import sys
import numpy as np
from itertools import combinations_with_replacement

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from profiles import Kernel, measures
from kernel import C
from math import comb


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "full"))
from costs import cyc_angles, flat_angles


def value(x, y, d):
    data = np.loadtxt(Path(__file__).resolve().with_name("table.txt"), skiprows=1) / 1e11
    b = [1 / 4320, 1 / 7920, 17 / 1056, 5 / 4488, 17 / 108, 4 / 2145, 323 / 990, 190 / 1287, 1]

    def v(x):
        return np.stack(
            [comb(5, i) * x**i * (1 - x) ** (5 - i) / (1 + x / 2) ** 7 for i in range(5)], axis=1
        )

    X, Y = v(x), v(y)
    U = 1 + (x + y) / 4 - d / 8
    q = (1 + x / 2) * (1 + y / 2)
    T = [np.ones_like(x), U]
    for k in range(1, 8):
        T.append(((14 + 2 * k) * U * T[-1] - k * q * T[-2]) / (14 + k))
    cost = 0
    for z, coeff, h in zip(T, b, data):
        A = np.zeros((5, 5))
        for (i, j), val in zip(combinations_with_replacement(range(5), 2), h):
            A[i, j] = A[j, i] = val
        cost += z * coeff * ((X @ A) * Y).sum(axis=1)
    return cost


def base(x):
    return (1 - x) / (1 + x / 2) ** 5


def D(x):
    return x**2 * base(x) * (1 - x / 2)


def run():
    gamma = 13680 / 39168
    k = Kernel(22)
    for name, s, b, rho in measures(np.arange(4, 102, 2), 26):
        if name not in ("cyclic", "flat"):
            continue
        use = (s >= 4 - 1e-8) & (s <= 100)
        s, b = s[use], b[use]
        _, w = k(s)
        T = b[s >= 6] @ w[s >= 6]
        S = (s[s < 6] - 4) / 2
        W = b[s < 6]
        top = np.loadtxt(Path(__file__).resolve().with_name("table.txt"), skiprows=1)[0, :5] / 1e11
        h = (
            sum(top[i] * comb(5, i) * S**i * (1 - S) ** (5 - i) for i in range(5))
            / (1 + S / 2) ** 7
        )
        B = (W @ h - 4320) ** 2 / 4320
        target = B + W @ (S * (1 - S)) / 1000 + C * (16 * rho - 1)
        print(name, "T", T, "B", B, "required E+J+T", target)
        r, t, d, wt = flat_angles() if name == "flat" else cyc_angles()
        ok = (r < 6) & (t < 6)
        x, y, d, wt = (r[ok] - 4) / 2, (t[ok] - 4) / 2, d[ok], wt[ok]
        exact = wt * value(x, y, d)
        for low, high in [(4, 6), (6, 8), (8, 10), (10, 12), (12, 14), (14, 25)]:
            use = (d >= low - 1e-9) & (d < high - 1e-9)
            print("signed from", low, exact[use].sum())
        ok = ((d > 8) & (d < 10)) | ((d > 12) & (d < 14))
        J = exact[ok].sum()
        long = d >= 14
        height = (d / 2 - 4 - x - y) / ((1 + x / 2) * (1 + y / 2))
        H = (np.maximum(height**2 - 4, 0) / 12) ** 2
        L = gamma * (wt[long] @ (base(x) * base(y) * H)[long] - W @ (base(S) ** 2))
        Dsum = (wt[long] @ (D(x) + D(y))[long] - 10 * (W @ D(S))) / 29
        print("chords", wt[long].sum(), "cap square net", L, "radial net", Dsum)
        print("J", J, "E+J+T", L + Dsum + J + T)
        for j in np.argsort(-exact * ok)[:4]:
            print("open band", np.round([4 + 2 * x[j], 4 + 2 * y[j], d[j], exact[j], wt[j]], 4))
        for j in np.argsort(-exact * long)[:3]:
            print("long chord", np.round([4 + 2 * x[j], 4 + 2 * y[j], d[j], exact[j], wt[j]], 4))


if __name__ == "__main__":
    run()
