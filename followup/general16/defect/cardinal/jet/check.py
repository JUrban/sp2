"""Independent contour and Hankel checks of the angular function in jet.pdf.

Numerical diagnostics only. Uses Python 3, mpmath, SciPy and NumPy.
"""

from functools import lru_cache

from mpmath import mp
import numpy as np
from numpy import pi
from scipy.special import jv, roots_legendre


def psi(z):
    q = mp.expjpi(z)
    a = 16 * q * mp.fsum(q ** (j * (j + 1)) for j in range(32)) ** 4
    b = (1 + 2 * mp.fsum(q ** (j * j) for j in range(1, 33))) ** 4
    c = (1 + 2 * mp.fsum((-q) ** (j * j) for j in range(1, 33))) ** 4
    tau = -mp.log(16) - mp.pi * 1j * z - mp.log(a / (16 * q * b))
    return ((b * b - a * a) / 2 - a * b * tau) / (a * b * c) ** 2


def panels(points, n):
    x, w = roots_legendre(n)
    h = np.diff(points)[:, None] / 2
    return (np.asarray(points)[:-1, None] + h * (1 + x)).ravel(), (w * h).ravel()


@lru_cache(None)
def rule(n):
    mp.dps = 95
    height, v = panels([0.045, 0.085, 0.16, 0.28, 0.5, 0.75, 1.0], n)
    across, h = panels([0, 0.5, 1, 1.5, 2], n)
    z, w = [], []

    def add(a, b, m):
        z.append(a)
        w.append(b * complex(1j * psi(mp.mpc(a) - m)))

    # Real part after combining the two outer contours by reflection.
    for t, b in zip(height, v):
        add(2 + 1j * t, 2j * b, 2)
        add(1j * t, -2j * b, 0)
    for x, b in zip(across, h):
        add(2 - x + 1j, -2 * b, 2)
    return np.array(z), np.array(w)


def radial(s, n, derivative=False, dual=False):
    z, w = rule(n)
    if dual:
        z, w = -1 / z, -w * z**-10
    if derivative:
        w = w * (1j * pi * z)
    return np.real(np.exp(1j * pi * np.outer(s, z)) @ w)


def main(n):
    s = np.array([0.5, 1, 1.5, 2, 3, 4, 5, 6, 7, 8, 10, 12, 16, 24, 40, 52, 80])
    vals = radial(s, n)
    ders = radial(s, n, derivative=True)
    freq = radial(s, n, dual=True)
    x, w = panels(np.linspace(0, 20, 169), n)
    h = w * radial(x * x, n) * x**10
    hankel = np.array([2 * pi / y**9 * (h @ jv(9, 2 * pi * x * y)) for y in np.sqrt(s)])
    print("order", n)
    print("s        U(sqrt s)       dU/ds         Fourier U       Hankel U")
    for row in zip(s, vals, ders, freq, hankel):
        print("%4.1f    % .6e   % .6e   % .6e   % .6e" % row)
    print("Hankel difference", abs(hankel - freq).max())
    head = np.max(np.abs(vals[s >= 2]))
    slope = abs(ders[s == 2][0] - pi / 128)
    flat = np.max(np.abs(ders[s >= 3]))
    zeros = np.max(np.abs(freq[(s >= 4) & (s % 2 == 0)]))
    print("errors at samples", head, slope, flat, zeros)
    assert max(head, slope, flat, zeros, abs(hankel - freq).max()) < 1.0e-10
    assert min(abs(freq[(s >= 4) & (s % 2 == 1)])) > 1.0e-8


if __name__ == "__main__":
    for n in (24, 35):
        main(n)
