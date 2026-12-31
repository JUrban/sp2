"""Numerical effect on the earlier fitted data. Not used in the proof."""

import math
import sys
from pathlib import Path

import numpy as np
from scipy.special import beta, betainc, eval_genlaguerre

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root))
from data import hi, lo, q
from sphere import blocks, p

# spectrum.py imports its own data module
del sys.modules["data"]
sys.path.insert(0, str(root.parent))
from spectrum import samples

q = float(q)


def step(s, a, b):
    def h(t):
        return np.exp(-1 / np.maximum(t, 1e-8))

    t = (s - a) / (b - a)
    return h(t) / (h(t) + h(1 - t))


def ball(s, r, gradient):
    t = np.clip(1 - s / (4 * r * r), 0, 1)
    w = betainc(8.5, 0.5, t)
    if not gradient:
        return w
    b1 = betainc(9.5, 0.5, t) * 8.5 / 9
    return 9 / 8 * (4 / 17 * np.sqrt(1 - t) * t**8.5 / beta(8.5, 0.5) - w + 2 / 17 * b1)


def lens(s, gradient=True):
    r = (0.904, 0.907) if gradient else (0.934, 0.935)

    def pair(s):
        return np.array([ball(s, a, gradient) / ball(q, a, gradient) for a in r])

    slopes = (pair(q + 1e-6) - pair(q - 1e-6)) / 2e-6
    f = (-6.9 - slopes[1]) / (slopes[0] - slopes[1])
    return np.array([f, 1 - f]) @ pair(s)


def gauss(s, row):
    z = s * np.pi**2 / 4
    return np.exp(-z) * sum(
        float(c) * eval_genlaguerre(j, 7, 2 * z) / math.comb(j + 7, j) for j, c in enumerate(row)
    )


def show(x, m, keep):
    eta = step(x, 2.22409, 2.22410) * step(x, 2.224941, 2.22494)
    theta = step(x, 8.99, 8.91)
    psi = step(x, 3.51, 3.5)
    sigma = step(x, 9.5, 9.4)
    w = eta * lens(x)
    d2 = m @ ((w - eta * lens(x, False)) ** 2)
    gap = m @ ((1 - eta) ** 2 * psi**2)
    d = x / q
    z = np.sqrt(d) - 1
    A0 = sum(float(c) * z**i for (i, j), c in blocks()[0].items() if j == 0)
    S = m @ (A0 * w)
    M = m @ (w * w)
    r = theta * np.polynomial.polynomial.polyval(1 - d / 2, np.array(p, float)) + 0.11 * w
    D2 = m @ (r**2)
    budget = ((np.pi / 1.2) ** 8 * 1.0001 / 0.0945 - 1 - m @ (sigma * np.exp(-1.2 * x))) * np.exp(
        1.2 * 9.5
    )
    a = 0.11 / (4700 - 260)
    s = 8.75 + a * ((151000 + 260) * 0.28 + (25000 + 4700) * 0.20)
    e, f = [
        m @ (sigma * (gauss(x, row) - w) ** 2) + v * v * budget
        for row, v in ((hi, 7e-6), (lo, 3e-6))
    ]
    lhs = 2 * 7380 * S - 7380**2 - (7184 + a * 4700 * 260) * M
    group = s / 4 / a * (D2 / 8.75 + a * (151000 + 260) * e / 0.28 + a * (25000 + 4700) * f / 0.20)
    other = a * 5e6**2 / 2 * (0.2 / 0.00011 * d2 + 0.00011 / 0.2 * f) + 0.75 * (
        36 + 16 * e + 240**2 * f
    )
    print(keep, "M S D", round(M, 5), round(S, 5), round(D2**0.5, 4))
    print("errors upper lower ball", *(round(t**0.5, 8) for t in (e, f, d2)))
    print("score before gap penalty", round(lhs - group - other, 2))
    print("gap squared", "%.9g" % gap, "penalty at B=5e6", "%.9g" % (5e6**4 * gap))


if __name__ == "__main__":
    x, m, rho = samples()
    i = x < 9.5
    x = x[i]
    m = m[i]
    print("sample rho", rho)
    show(x, m, "full")
    i = np.argsort(m)[-12:]
    show(x[i], m[i], "main only")
