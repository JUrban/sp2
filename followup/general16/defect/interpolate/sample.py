"""Independent numerical Hankel check of the moving pole formulas. Not a proof."""

from mpmath import mp
import numpy as np
from numpy import pi
from scipy.special import jv, roots_legendre

mp.dps = 120
L = mp.log(16)


def th(z):
    q = mp.expjpi(z)
    a = 16 * q * mp.fsum(q ** (n * (n + 1)) for n in range(19)) ** 4
    b = (1 + 2 * mp.fsum(q ** (n * n) for n in range(1, 21))) ** 4
    c = (1 + 2 * mp.fsum((-q) ** (n * n) for n in range(1, 21))) ** 4
    return a, b, c


def vertical(t):
    if t < 1:
        c, b, a = th(1j / t)
        return a.real / t**2, b.real / t**2, c.real / t**2
    return tuple(x.real for x in th(1j * t))


def off(y):
    # Evaluate b(-1/2+i/(4y)) directly or by S and T^2
    if y <= mp.mpf(".5"):
        return th(-mp.mpf(".5") + 1j / (4 * y))[1]
    return -4 * y * y * th(mp.mpf(".5") + 1j * y)[1]


def mesh(breaks, order):
    z, w = roots_legendre(order)
    l, r = np.array(breaks[:-1])[:, None], np.array(breaks[1:])[:, None]
    return (l + (r - l) * (1 + z) / 2).ravel(), ((r - l) * w / 2).ravel()


def weight(t):
    a, b, c = vertical(t)
    h = c * c / (a * b)
    f = (a + b) / (a * b * c * c)
    j = c / (a * b) ** 2
    psi = -f * mp.log(a / b) - 2 / (a * b * c)
    return h, j, psi


class Pair:
    def __init__(self, t, k):
        self.t = mp.mpf(t)
        a, b, c = vertical(self.t)
        h, j, psi = weight(self.t)
        self.h = h
        self.D = c**4 / (4 * mp.pi * h)
        self.B = h * psi / j
        self.A = a * a * b * b
        self.mass = c * c * (a * a + b * b)
        self.remainder = [
            (0, h + 2, -(h + 2) * L + mp.mpf(".5") - h * (2 + self.B)),
            (1, mp.mpf(1) / 16, -(L + 2 + self.B) / 16),
        ]
        self.gy, w = mesh(
            [0, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0, 18.0, 26.0], k
        )
        self.gw = w * np.array([float(self.reg_g(mp.mpf(y))) for y in self.gy])
        self.fy, w = mesh(
            [0, 0.025, 0.08, 0.15, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 5, 8, 12, 17, 26], k
        )
        self.fw = w * np.array([float(self.reg_f(mp.mpf(y))) for y in self.fy])

    def reg_g(self, y):
        if y < mp.mpf(".045"):
            return 0
        h, j, psi = weight(y)
        if h == self.h:
            r = j * mp.quad(lambda u: 8 * u * u / (4 + (1 - u * u) * h) ** 2, [0, 1])
        else:
            r = (h * psi - self.B * j) / (h - self.h)
        if y > 2:
            r -= sum((a * mp.pi * y + b) * mp.exp(mp.pi * k * y) for k, a, b in self.remainder)
        return self.D * r

    def reg_f(self, y):
        if y < mp.mpf(".013"):
            return 0
        u, v = off(y).real, -off(y).imag
        h = -4 * v * v / (u * u + v * v)
        phi = mp.arg(mp.mpc(u, v))
        K = (2 * y) ** 6 * (v - u * phi) / (v * v * (u * u + v * v))
        J = (2 * y) ** 6 * 2 * v / (u * u + v * v) ** 2
        w = self.D * (h * K - self.B * J) / (h - self.h)
        if y > 1:
            w -= self.A
        return w

    def g(self, s):
        s = np.asarray(s)
        val = 4 * np.sin(np.pi * s) ** 2 * (np.exp(-pi * s[..., None] * self.gy) @ self.gw)
        for k, a, b in self.remainder:
            a, b = float(a * self.D), float(b * self.D)
            z = s - k
            val += 4 * pi * np.sinc(z) ** 2 * np.exp(-2 * pi * z) * (a + (2 * pi * a + b) * z)
        return val

    def difference(self, s):
        s = np.asarray(s)
        return -2 * np.sin(pi * s / 2) * (np.exp(-pi * s[..., None] * self.fy) @ self.fw) - float(
            self.A
        ) * np.sinc(s / 2) * np.exp(-pi * s)

    def f(self, s):
        t = float(self.t)
        return np.exp(-pi * s / t) / t**8 + self.difference(s)


def hankel(fn, s, order):
    x, w = mesh(np.linspace(0, 22, 171), order)
    u = fn(x * x) * w * x**15
    return np.array(
        [
            u.sum() * (2 * pi**8 / 5040)
            if r2 == 0
            else (u @ (jv(7, 2 * pi * x * np.sqrt(r2)) / (x * np.sqrt(r2)) ** 7)) * 2 * pi
            for r2 in s
        ]
    )


def bw(t):
    # Theta series at the two periods. Use only unit vectors in Hamming space here.
    g = mp.exp(-mp.pi / t)
    even = 1 + 2 * mp.fsum(g ** (4 * j * j) for j in range(1, 40))
    odd = 2 * mp.fsum(g ** ((2 * j + 1) ** 2) for j in range(40))
    half = mp.fsum(g ** ((2 * j + mp.mpf(".5")) ** 2) for j in range(-39, 40))
    a = [1, 0, 140, 448, 870, 448, 140, 0, 1]
    return (
        mp.fsum(m * even ** (16 - 2 * k) * odd ** (2 * k) for k, m in enumerate(a))
        + 2048 * half**16
    ) / t**8


if __name__ == "__main__":
    s = np.r_[
        0,
        0.18,
        0.51,
        0.88,
        1.0,
        1.25,
        1.8,
        1.97,
        2.0,
        2.33,
        3.0,
        3.99,
        4.0,
        4.05,
        4.6,
        5.0,
        6.0,
        6.6,
        7.0,
        8.0,
        9.2,
        12.0,
        21.0,
        35.0,
    ]
    for t in (".4", ".75", "1", "1.75", "3.5"):
        p = Pair(t, 35)
        f, g = p.f(s), p.g(s)
        x, y = hankel(p.g, s, 33), hankel(p.f, s, 33)
        w = np.max(abs(x - f))
        v = np.max(abs(y - g))
        e = float(abs(p.mass / 16 + p.A - bw(p.t)))
        print(
            "width",
            t,
            "physical",
            f"{w:.3g}",
            "reciprocal",
            f"{v:.3g}",
            "theta",
            f"{e:.3g}",
            flush=True,
        )
        print(
            "mass",
            mp.nstr(p.mass, 10),
            "contact-side samples",
            *[f"{u:.6g}" for u in p.difference(np.r_[5.0, 7.0, 9.0, 11.0])],
        )
        assert w < 5e-9 and v < 5e-9 and e < 1e-80
        assert np.min(p.g(np.linspace(0, 16, 4097))) > -1e-14
