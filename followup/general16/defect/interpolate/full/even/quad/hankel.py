"""Independent quadrature test of the directional kernels. Not a sign proof."""

import sys
from pathlib import Path
from math import factorial
from scipy.special import jv

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from contact import Derivative
from sample import L, Pair, mp, mesh, np, pi, hankel, weight, vertical, off


class Harmonic(Pair):
    def __init__(self, k=38):
        self.remainder = [
            (1, mp.mpf(1) / 96, -(L + 3) / 96),
            (0, mp.mpf(13) / 12, -(13 * L + 14) / 12),
        ]
        self.D = -mp.mpf(32768) / mp.pi
        self.gy, w = mesh(
            [0, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0, 18.0, 26.0], k
        )
        self.gw = w * np.array([float(self.reg_g(mp.mpf(y))) for y in self.gy])

    def reg_g(self, y):
        if y < mp.mpf(".038"):
            return 0
        h, j, psi = weight(y)
        a, b, c = vertical(y)
        r = (psi / 6 + (psi - j / 6) / h) / (a + b)
        if y > 2:
            r -= sum((a * mp.pi * y + b) * mp.exp(mp.pi * k * y) for k, a, b in self.remainder)
        return self.D * r


def hankel20(fn, s):
    x, w = mesh(np.linspace(0, 22, 171), 43)
    v = fn(x * x) * x**19 * w
    return np.array(
        [
            2 * pi**10 / factorial(9) * v.sum()
            if ss == 0
            else 2 * pi * (v @ (jv(9, 2 * pi * x * np.sqrt(ss)) / (x * np.sqrt(ss)) ** 9))
            for ss in s
        ]
    )


def phys(y):
    # Evaluate the physical-integral formulas, scaled by exp(-4*pi*y).
    if y < mp.mpf(".012"):
        return [0.0, 0.0]
    b = -off(y) / (4 * y * y)
    u, v = b.real, b.imag
    alpha = mp.pi - mp.arg(b)
    r = abs(b)
    t, z = -u / r, v / r
    a = z + 5 * z**3 / 3 - (1 + 2 * z * z) * t * alpha
    p = (3 - 2 * z * z) * alpha - 3 * z * t
    fac = mp.exp(-4 * mp.pi * y) / v**4
    return float(fac * r * a / 2), float(fac * p / 24)


def physical(s):
    y, w = mesh(
        [0, 0.02, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0, 18.0, 26.0], 34
    )
    vals = np.array([phys(mp.mpf(v)) for v in y])
    vals[y > 1] -= pi / 8192 * np.array([1.0, 0.25])
    u = s - 4
    out = np.exp(-pi * u[:, None] * y) @ (vals * w[:, None])
    # Add the exact integral of the leading term on y>1.
    out = -16384 / pi * np.sin(pi * u / 2)[:, None] * out
    out -= (np.sinc(u / 2) * np.exp(-pi * u))[:, None] * np.array([1.0, 0.25])
    return out[:, 0], 4 * out[:, 1]


if __name__ == "__main__":
    a, f = Derivative(36), Harmonic()
    t = np.r_[
        0.0,
        2.0,
        4.0,
        4.025,
        4.2,
        4.7,
        5.0,
        5.8,
        6.0,
        6.1,
        7.0,
        7.5,
        8.0,
        9.0,
        10.0,
        11.0,
        12.0,
        13.0,
        14.0,
        15.0,
    ]
    ac = hankel(a.g, t, 40)
    fc = hankel20(f.g, t)
    print("first shells A", ac[:3], "F", fc[:3], flush=True)
    assert np.max(abs(ac[:3] - [4320, 120, -1])) < 1e-8
    assert np.max(abs(fc[1:3] - [-80 / 3, -1])) < 1e-9
    s = t[2:]
    aa, ff = physical(s)
    diffa = max(abs(aa - ac[2:]))
    difff = max(abs(ff - fc[2:]))
    print("max errors", f"{diffa:.4g}", f"{difff:.4g}")
    assert max(diffa, difff) < 1e-10
    for x, u, v in zip(s, aa, ff, strict=True):
        if x % 2:
            ratio = x * v / (4 * u)
            print(f"s {x:6.3f} A {u:.8g} F {v:.8g} ratio {ratio:.7g}")
            assert 1 / 36 < ratio < 1
    s = np.linspace(0.0005, 18.0005, 18001)
    theta = -s * f.g(s) / (4 * a.g(s))
    print("sampled Fourier ratio", f"{min(theta):.7g}", f"{max(theta):.7g}")
    assert 1 / 36 < min(theta) < 1 / 6 < max(theta) < 13 / 54
    assert all(theta[s < 1] > 1 / 6) and all(theta[s > 1] < 1 / 6)
    assert abs(-f.g(1) / (4 * a.g(1)) - 1 / 6) < 1e-12
    print("checks passed")
