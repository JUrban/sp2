"""Numerical evaluation for squared distances at least four. No interval claims."""

import numpy as np
from mpmath import mp
from scipy.special import roots_legendre

C = 24576 / 5


def measure(y):
    # Direct theta series with a change of cusp at y=1/2.
    if y < 0.016:
        return 0.0, 0.0
    y = mp.mpf(y)
    q = mp.exp(-mp.pi * (1 / (4 * y) if y < 0.5 else y))
    z = mp.mpc(0, -q if y < 0.5 else q)
    m = (1 + 2 * mp.fsum(z ** (j * j) for j in range(1, 16))) ** 4
    if y < 0.5:
        m = m / (4 * y * y)
    else:
        m = -m
    v = -m.imag / abs(m)
    t = m.real / abs(m)
    alpha = mp.arg(mp.conj(m))
    K = (v - alpha * t) / (v * v * abs(m) ** 3)
    X = K + (K - v / (3 * abs(m) ** 3)) / (2 * v * v)
    scale = mp.exp(-4 * mp.pi * y) / mp.pi
    return float(4 * K * scale), float(16384 * (X - mp.mpf(6) / 5 * K) * scale - 2 * (y > 1))


class Kernel:
    def __init__(self, k=24):
        z, w = roots_legendre(k)
        grid = np.array(
            [
                0.016,
                0.03125,
                0.0625,
                0.13,
                0.2,
                0.3,
                0.45,
                0.6,
                0.75,
                1,
                1.3,
                1.8,
                2.5,
                4,
                6,
                9,
                13,
                16,
            ]
        )
        h = np.diff(grid)[:, None] / 2
        self.y = (grid[:-1, None] + h * (1 + z)).ravel()
        with mp.workdps(145):
            self.coef = np.array([measure(y) for y in self.y]) * (h * w).reshape(-1, 1)

    def __call__(self, s):
        x = np.array(s) - 4
        assert np.min(x) >= -2e-10
        a, b = np.moveaxis(np.exp(-np.pi * x[..., None] * self.y) @ self.coef, -1, 0)
        t = np.sin(np.pi * x / 2)
        return -t * a, np.sinc(x / 2) * np.exp(-np.pi * x) + t * b

    def slope(self):
        a, b = np.sum(self.coef, axis=0)
        return -np.pi * a / 2, -np.pi + np.pi * b / 2


if __name__ == "__main__":
    for k in (18, 30):
        K = Kernel(k)
        print(k, "derivative", K.slope())
        s = np.r_[
            4.0,
            4.005,
            4.01,
            4.05,
            4.1,
            4.25,
            4.5,
            5.0,
            5.5,
            5.75,
            6.0,
            7.0,
            8.5,
            9.0,
            11.0,
            13.0,
            15.0,
        ]
        f, g = K(s)
        for t, a, b in zip(s, f, g):
            print("%6.3f %14.9g %14.9g" % (t, a, b))
