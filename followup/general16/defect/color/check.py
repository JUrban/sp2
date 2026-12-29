"""Numerical cross-check of the second modular pair in color.tex.

The proof is analytic. These diagnostic quadratures assume mpmath, NumPy
and SciPy. Reuse the integration and theta conventions of modular.tex.
"""

from pathlib import Path
import sys
import numpy as np
from numpy import pi

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "solo16"))
from theta_check import g, lap, mp, theta, transform

mp.dps = 155


def psi(a, b, c, ell):
    """ell = log(a/b)."""
    return -((a * a + 4 * a * b + b * b) * ell + 3 * (b * b - a * a)) / (3 * a * b * c**3)


def regular_h(t):
    if t < mp.mpf(".05"):
        return 0.0
    if t < 1:
        a, b, c = theta(1j / t)
        ans = t**6 * psi(c, b, a, mp.log(c / b))
    else:
        a, b, c = theta(1j * t)
        ans = psi(a, b, c, mp.log(a / b))
    if t > 2:
        L = mp.log(16)
        ans -= (mp.pi * t - L - 3) * mp.exp(mp.pi * t) / 48 + 2 * (mp.pi * t - L) - mp.mpf(11) / 6
    return float(mp.re(ans))


def h(s):
    s = np.asarray(s)
    v = 4 * np.sin(pi * s) ** 2 * lap(regular_h, s)
    L = np.log(16)
    for k, A, B in [(0, 2, -11.0 / 6 - 2 * L), (1, 1.0 / 48, -(L + 3) / 48)]:
        u = s - k
        v += 4 * pi * np.sinc(u) ** 2 * np.exp(-2 * pi * u) * (A + (2 * pi * A + B) * u)
    return v


def regular_k(t):
    if t < mp.mpf(".018"):
        return 0.0
    if t < mp.mpf(".5"):
        a, b, c = theta(-mp.mpf(".5") + 1j / (4 * t))
        U, V = mp.re(c), mp.im(c)
        ans = (
            (mp.mpf(32) / 3)
            * t**6
            * ((3 * U**2 + V**2) * mp.arg(c) - 3 * U * V)
            / (V**3 * (U**2 + V**2))
        )
    else:
        a, b, c = theta(mp.mpf(".5") + 1j * t)
        ans = psi(c, b, a, mp.log(c / b) + 2j * mp.pi)
    if t > 1:
        ans -= mp.pi * mp.exp(3 * mp.pi * t) / 1024 - 23 * mp.pi * mp.exp(mp.pi * t) / 768
    return float(mp.re(ans))


def k(s):
    s = np.asarray(s)
    v = 2 * np.cos(pi * s / 2) * lap(regular_k, s)
    for j, A in [(1, 23 * pi / 768), (3, pi / 1024)]:
        u = s - j
        v += A * np.sinc(u / 2) * np.exp(-pi * u)
    return v


if __name__ == "__main__":
    s = np.array(
        [
            0,
            0.12,
            0.57,
            1,
            1.51,
            2,
            2.4,
            3.0,
            3.8,
            4,
            4.7,
            5,
            6,
            6.8,
            7.1,
            8,
            9,
            10,
            11,
            12,
            16,
            21,
            30,
        ]
    )
    v, g0 = k(s), h(s)
    t, r = transform(h, np.sqrt(s)), transform(k, np.sqrt(s))
    print("Squared radius      k            Hankel(h)       h           Hankel(k)       g-h")
    for row in zip(s, v, t, g0, r, g(s) - g0):
        print("%6.2f      % .7e  % .7e  % .7e  % .7e  % .7e" % row)
    print("Maximum absolute errors", max(abs(t - v)), max(abs(r - g0)))
    print("k(1), k(sqrt(3)), h(0) relative to pi", v[3] / pi, v[7] / pi, g0[0] / pi)
    if max(abs(t - v)) > 1.0e-10 or max(abs(r - g0)) > 1.0e-9:
        raise ArithmeticError("Unexpected Fourier discrepancy")
