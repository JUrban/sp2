"""Fixed rational inputs, ball arithmetic and Fourier pairs."""

import json
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path

from flint import arb as R
from flint import arb_poly as Poly
from flint import ctx as ctx

q = Q("2.22443812")
r = Q("0.09487804109699087")
gamma = Q("0.00080137")
A = 915
B = 12900
C = 3480000000
delta = Q(".0183")
wide = Q(".08")
nrad = 48
L = 38
DSTAR = 73
E1 = Q(".0078")
E2 = Q(".103")
source = Path(__file__).parent
raw = json.loads((source / "kernels.json").read_text())


def ball(t):
    if isinstance(t, R):
        return t
    t = Q(t)
    return R(t.numerator) / t.denominator


def volume():
    return R.pi() ** 8 / 40320


def ratio(a):
    return Q(a.numerator, a.denominator)


def kernel(name, physical=False):
    a, d, v = raw[name]
    a = R(a) / d
    u = [ball(c) for c in v]
    if physical:
        u = [x * (-1) ** j for j, x in enumerate(u)]
    g = Poly(
        [
            sum(u[j] * comb(j, i) for j in range(i, len(u))) * (-2) ** i * 5040 / factorial(i + 7)
            for i in range(len(u))
        ]
    )
    return (a, g * (a / R.pi()) ** 8) if physical else (R.pi() ** 2 / a, g)


def field(name, physical=False):
    a, g = kernel(name, physical)

    def value(s):
        t = a * s
        return g(t) * (-t).exp()

    return value


def bessel(n):
    return Poly([R((-1) ** i * 5040) / (factorial(i) * factorial(i + 7)) for i in range(n)])


def profile():
    # r' is the physical squared length in the unit ball
    return bessel(nrad)(Poly([0, R.pi() ** 2 * ball(q)])) * 7384


def radialpoly():
    p = profile()
    z = (A + 2 * p) ** 2
    return p, z, z - A * A


def integral(poly):
    return 8 * volume() * sum(t / (8 + i) for i, t in enumerate(poly.coeffs()))


def moment(poly, n):
    return 8 * volume() * sum(t / (8 + n + i) for i, t in enumerate(poly.coeffs()))


def model():
    data = []
    for row in (source / "model.txt").read_text().splitlines():
        s, m = map(Q, row.split())
        assert 0 < s < Q("32.4185") and m > 0
        data.append((s, m))
    assert len(data) == 716
    return data


def wave(s):
    if abs(s - q) >= wide:
        return R(0)
    assert abs(s - q) < wide - Q(".001")
    return (-3 * ball(s - q)).exp()


def band():
    return [
        (ball(s), ball(m), wave(s), (ball(s / q).sqrt() - 1) / ball(delta))
        for s, m in model()
        if abs(s - q) < wide
    ]
