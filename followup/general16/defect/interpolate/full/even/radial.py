"""Independent real-axis Hankel test of the samples. Not used in the proof."""

import sys
from pathlib import Path
from math import factorial
import numpy as np
from scipy.special import jv
from mpmath import mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from sample import mesh, Pair, vertical, th, weight

pi = np.pi


def coeff(l, e, h, B):
    # Extract the principal part by discrete Cauchy integration.
    # Split off the log(q) term first. The coefficient pair multiplies pi*y and 1.
    n = 96
    y = mp.mpf("3.7")
    sums = [[0, 0] for k in range(l)]
    if not l:
        return []
    for i in range(n):
        w = mp.mpc(mp.mpf(2 * i) / n, y)
        q = mp.expjpi(w)
        a, b, c = th(w)
        L = mp.log(a / b / q)
        j = c / (a * b) ** 2
        Q = j / ((a * b) ** (l - 2) * (a + b) ** e * (c * c / (a * b) - h))
        r = (a + b) / c
        for k in range(l):
            sums[k][0] += Q * r * q**k / n
            sums[k][1] += Q * (-2 - B - L * r) * q**k / n
    return [(k, x.real, y.real) for k, (x, y) in enumerate(sums)]


class Kernel(Pair):
    def __init__(self, l, e, t, order):
        self.l = l
        self.e = e
        self.nu = 4 * l + 2 * e
        t = self.t = mp.mpf(t)
        a, b, c = vertical(t)
        self.h, hj, ps = weight(t)
        self.B = self.h * ps / hj
        self.D = a * b * c**2 / (4 * mp.pi) * (a * b) ** (l - 2) * (a + b) ** e
        self.remainder = coeff(l, e, self.h, self.B)
        self.origin = (a * b) ** l * ((a + b) / 2) ** e
        self.pole = (
            -e
            * (a * b) ** l
            * c
            * mp.log(a / b)
            / (2 ** (2 * l + 2) * mp.pi * vertical(mp.mpf(1))[0] ** (2 * l + 1))
        )
        self.gy, w = mesh(
            [0, 0.035, 0.08, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0, 18.0, 24.0], order
        )
        self.gw = w * np.array([float(self.reg_g(mp.mpf(y))) for y in self.gy])

    def reg_g(self, y):
        if y < mp.mpf(".035"):
            return 0
        a, b, c = vertical(y)
        h, j, psi = weight(y)
        assert h != self.h
        r = (h * psi - j * self.B) / ((h - self.h) * (a * b) ** (self.l - 2) * (a + b) ** self.e)
        if y > 2:
            r -= sum((a * mp.pi * y + b) * mp.exp(mp.pi * k * y) for k, a, b in self.remainder)
        return self.D * r

    def predicted(self, n):
        return float(
            self.t ** (-self.nu) * mp.exp(-2 * mp.pi * n / self.t)
            + (-mp.exp(-mp.pi)) ** n * self.pole
            - (n == 0) * self.origin
        )


def check(l, e, t, order):
    p = Kernel(l, e, t, order)
    nu = p.nu
    x, w = mesh(np.linspace(0, 22, 201), order)
    weights = w * p.g(x * x) * x ** (2 * nu - 1)
    origin = weights.sum() * 2 * pi**nu / factorial(nu - 1)
    diff = [abs(origin - p.predicted(0))]
    for n in range(1, 9):
        r = x * np.sqrt(2 * n)
        f = 2 * pi * (weights @ (jv(nu - 1, 2 * pi * r) / r ** (nu - 1)))
        diff.append(abs(f - p.predicted(n)))
    scale = 1 + abs(p.predicted(0)) + abs(float(p.pole)) * np.exp(-pi)
    err = max(diff) / scale
    print(
        f"d {2 * nu:2d} t {t} order {order} pole {float(p.pole):.6g} origin {p.predicted(0):.6g} normalized max error {err:.3g}",
        flush=True,
    )
    return err


if __name__ == "__main__":
    for d in range(4, 33, 4):
        for t in (".78", "1.36"):
            err = check(*divmod(d // 4, 2), t, 30)
            assert err < 2e-7
