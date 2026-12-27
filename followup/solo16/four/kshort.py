"""Numerical modular basis on short shells."""

import numpy as np
from mpmath import mp

mp.dps = 100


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
    e3 = (
        x**3
        + 9 * x * x / 26
        + 9 * x / 286
        + mp.mpf(1) / 1716
        - y * (x * x / 6 + 8 * x / 195 + mp.mpf(223) / 120120)
    )
    return [-z * u * 2 ** (7 + 8 * j) / mp.pi for j, u in enumerate([1, e1, e2, e3])]


freq = np.array([0, 2, 4, 6])
m0 = np.array([[32, 1, 0, 0], [2976 / 5, 168 / 5, 1, 0], [243200 / 21, 17540 / 21, 368 / 9, 1]])


def prep():
    t, w = np.polynomial.legendre.leggauss(56)
    bds = np.array([0.035, 0.10, 0.2, 0.4, 0.5, 0.75, 1, 1.5, 2, 3])
    a = bds[:-1, None]
    b = bds[1:, None]
    u = ((a + b + (b - a) * t) / 2).ravel()
    v = ((b - a) * w / 2).ravel()
    samples = np.array([kernels(float(x))[:3] for x in u], float)
    k = u >= 0.5
    # subtract Fourier poles on [1/2,infty)
    samples[k] -= (2 * np.exp(np.pi * u[k, None] * freq) * (-1.0) ** (freq / 2)) @ m0.T
    return u, samples * v[:, None]


u, V = prep()


def phi(s):
    s = np.asarray(s)
    D = s[..., None] - freq
    return (
        np.sin(np.pi * s[..., None] / 2) * (np.exp(-np.pi * s[..., None] * u) @ V)
        + (np.exp(-np.pi * 0.5 * D) * np.sinc(0.5 * D)) @ m0.T
    )


if __name__ == "__main__":
    s = np.arange(4, 12.25, 0.25)
    f = phi(s)
    for t, z in zip(s, f):
        print(
            t,
            *["%.6g" % x for x in z],
            *["%.4g" % (z @ np.array([0.5 * T * T, -T, 1])) for T in (10, 20, 30, 40)],
        )
