"""Arithmetic proofs and a separate numerical check of the contour orientations."""

import sympy as sp

t = sp.symbols("t")
P = (t + 4) ** 2 * t * (t**2 - 1) * (t**2 - 4)
data = [
    (32, 3),
    (4352, 33),
    (8160, 11),
    (96640, 33),
    (21760, 3),
    (2030208, 143),
    (165376, 11),
    (826880, 143),
]
Z = [sp.gegenbauer(j, 7, t / 4) for j in range(len(data))]
c = [sp.Rational(a, b) for a, b in data]
assert sp.expand(sum(a * g / g.subs(t, 4) for a, g in zip(c, Z)) - P) == 0
assert all(P.subs(t, j) <= 0 for j in range(-4, 3))
assert P.subs(t, 4) / c[0] == 4320 and all(a > 0 for a in c)
assert 4 * sp.binomial(16, 2) + 15 * 2 * 2**7 == 4320
print("Exact contact polynomial and normalization PASS")

# Optional numerical diagnostics only. The proof uses no numerical quadrature.
from mpmath import mp

mp.dps = 52
pi = mp.pi
I = mp.j


def powers(z):
    q = mp.expjpi(z)
    a = mp.jtheta(2, 0, q) ** 4
    b = mp.jtheta(3, 0, q) ** 4
    c = mp.jtheta(4, 0, q) ** 4
    return a, b, c


def phi(z):
    if z.imag < mp.mpf("0.3"):
        v = z - 1 if z.real > 0 else z + 1
        a, b, c = powers(-1 / v)
        return -(v**6) * a / (c * b) ** 2
    a, b, c = powers(z)
    return b / (a * c) ** 2


def vertical(t):
    if t < mp.mpf(".5"):
        a, b, c = powers(I / t)
        return t**6 * a / (b * c) ** 2
    a, b, c = powers(I * t)
    return c / (a * b) ** 2


def B(t):
    if t < mp.mpf(".5"):
        return (2 * t) ** 6 * B(1 / (4 * t))
    a, b, _ = powers(-mp.mpf(".5") + I * t)
    return I * a / abs(b) ** 4


radii = list(map(mp.mpf, ["0", ".5", "1", "1.75", "2", "2.25", "2.5", "3", "4.25", "5.5"]))
width = len(radii)
results = [[mp.mpc(0) for _ in radii] for j in range(5)]
nodes, weights = mp.gauss_quadrature(56, "legendre")


def integrate(cuts, callback):
    for lo, hi in zip(cuts, cuts[1:]):
        h = (hi - lo) / 2
        for x, w in zip(nodes, weights):
            callback(lo + h * (x + 1), w * h)


def arc(x, w):
    z = mp.expjpi(x)
    term = -w * pi * I * z * phi(z)
    for k, s in enumerate(radii):
        results[0][k] += term * mp.expjpi(s * z)
        results[1][k] += term * z ** (-8) * mp.expjpi(-s / z)
        results[2][k] += term * (z + 1) ** (-8) * mp.expjpi(-s / (z + 1))


def line(t, w):
    x = vertical(t)
    y = B(t)
    for k, s in enumerate(radii):
        if s > 2:
            results[3][k] += 2 * w * mp.sinpi(s) * x * mp.exp(-pi * s * t)
        results[4][k] += w * y * mp.exp(-pi * s * t) * mp.expjpi(-s / 2)


cuts = list(map(mp.mpf, ["0", ".0078125", ".03125", ".125", ".375", ".5"]))
integrate(cuts + [1 - x for x in reversed(cuts[:-1])], arc)
integrate([mp.mpf(0)] + [mp.mpf(2) ** j for j in range(-6, 8)], line)
print("Numerical check only")
for k, s in enumerate(radii):
    h, fh, ch, lap, other = [row[k] for row in results]
    diff = max(abs(h - fh), abs(ch - other), abs(h.imag))
    if s > 2:
        diff = max(diff, abs(h - lap))
    print(
        "s",
        s,
        "H",
        mp.nstr(h.real, 9),
        "transform of G",
        mp.nstr(ch.imag, 9),
        "discrepancy",
        mp.nstr(diff, 3),
    )
    assert diff < mp.mpf("1e-22")
print("Sampled orientations and scaling PASS")
