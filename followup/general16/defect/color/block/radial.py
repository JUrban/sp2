"""Independent numerical integral checks, not part of the proof.
Compare radial Fourier inversion in dimension 16 with direct Gaussians.
"""

from pathlib import Path
import numpy as np
from scipy.special import roots_legendre, jv
import json

T = np.array(
    [0.78, 0.85, 0.95, 1.065, 1.18, 1.29, 1.41, 1.55, 1.72, 1.92, 2.2, 2.56, 2.98, 3.54, 4.27, 5.1]
)
U = np.array([0.58, 0.65, 0.74, 0.85, 0.985, 1.14, 1.33, 1.57, 1.88, 2.25])
pi = np.pi


def quadrature(edges, k):
    x, w = roots_legendre(k)
    d = np.diff(edges)[:, None] / 2
    return (edges[:-1, None] + d * (x + 1)).ravel(), (d * w).ravel()


def check():
    n = np.array([0.0, 0.5, 1.25, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 12.0, 16.0, 20.0])
    # Integral in the real radius of the frequency variable.
    r, w = quadrature(np.linspace(0, 8, 33), 32)
    B = np.empty((len(n), len(r)))
    B[0] = 2 * pi**8 * r**15 / 5040
    a = np.sqrt(n[1:])[:, None]
    B[1:] = 2 * pi * r**8 * jv(7, 2 * pi * r * a) / a**7
    z = r * r
    p = pi * z * (z - 1)
    A = np.exp(-pi * 1.28 * z)
    P = (
        np.c_[A, z * A, p[:, None] * np.exp(-pi * z[:, None] * T), -p * A / (z + 0.2)]
        * (np.sinc(z) + np.sinc(z - 1))[:, None]
    )
    Q = np.exp(-pi * z[:, None] * U)
    Q = np.c_[Q, z[:, None] * Q]
    X = (B * w) @ P
    Y = (B * w) @ Q

    def g(t):
        return t ** (-8) * np.exp(-pi * n[:, None] / t)

    y, v = quadrature(np.array([0.0, 1.0]), 64)
    t, u = quadrature(np.r_[0.0, 2.0 ** np.arange(-1, 8)], 32)
    # This leaves the pole term on its complex horizontal ray.
    H = (g(1.28 - 1j * y) @ (v * np.exp(-pi * 1j * y))).real
    R = pi * g(1.28 + t - 1j).imag @ (u * np.exp(-pi * 0.2 * t))
    C = np.c_[(g(1.28 - 1j * y) @ v).real + H, H, -g(T - 1j).imag, R]
    J = np.c_[g(U), g(U) * (8 / (pi * U) - n[:, None] / U**2)]
    print("Maximum absolute errors. Compare radial Bessel quadrature with Gaussian formulas.")
    for i, d in enumerate(json.loads(Path(__file__).with_name("data.json").read_text())):
        x, b = [np.array(d[k]) / 1e14 for k in ("x", "b")]
        cut = n >= 4
        err = [
            np.max(np.abs(h))
            for h in [(X - C) @ x, (Y - J) @ b, ((X - C) @ x)[cut], ((Y - J) @ b)[cut]]
        ]
        print(i, "c %.2e j %.2e, at and beyond separation %.2e %.2e" % tuple(err))
        assert max(err) < 2e-8 and max(err[2:]) < 2e-14


if __name__ == "__main__":
    check()
