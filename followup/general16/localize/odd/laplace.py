"""Enclosures for the band kernel on odd shells, using Arb. See pay.pdf §5."""

from flint import arb, acb, ctx
from fractions import Fraction
import sys


def kernel(y, p, series):
    if not series:
        b = acb(0).modular_theta(acb(arb(1) / 2, y))[2] ** 4
        r = abs(b)
        v = b.imag / r
        alpha = p - b.arg()
        co = -b.real / r
    else:
        q = (-2 * p * y).exp()
        assert q < arb(68) / 100
        x = q
        m = q**3
        z = q * q
        a = b = arb(0)
        for _ in range(12):
            a += x
            x *= m
            m *= z
            b += x
            x *= m
            m *= z
        tail = arb(0, arb(10) ** -98)
        r = (1 + 2 * (a + b) + tail) ** 4
        c = (1 + 2 * (b - a) + tail) ** 4
        co = 1 - 2 * c / r
        v = 2 * (c * (r - c)).sqrt() / r
        alpha = 2 * (c / (r - c)).sqrt().atan()
    val = 4 * (v - co * alpha) / (p * v * v * r**3)
    assert val > 0
    return val


def run(n, series):
    p = arb.pi()
    h = arb(1) / n
    s0 = 5
    shells = list(range(s0, 16, 2))
    bounds = [[arb(0), arb(0)] for s in shells]
    z = (-p * h).exp()
    mesh = [z**s for s in shells]
    for i in range(n // 16, 2 * n + 1):
        t = i * h
        a = kernel(t, p, series)
        if i == n // 16:
            for b in bounds:
                b[1] += t * a
        e = (-p * t).exp()
        u = e**s0 * a * h
        r = e * e
        for b, M in zip(bounds, mesh):
            if i < 2 * n:
                b[0] += u * M
            if i > n // 16:
                b[1] += u / M
            u *= r
    for s, b in zip(shells, bounds):
        b[1] += 7 * (-2 * p * (s - 2)).exp() / (p * (s - 2))
        print(s, "magnitude", b[0].str(12), b[1].str(12))
    r0 = bounds[1][0] / bounds[0][1]
    r1 = bounds[1][1] / bounds[0][0]
    print("ratio and required price lower and upper")
    for x in [r0, r1]:
        print(x.str(11), (x / 17).str(11), (17 / x).str(11))
    assert r0 > arb(6382) / 100000 and r1 < arb(6413) / 100000 < arb(17) / 265
    print("0.06382 < ratio < 0.06413 < 17/265")
    return bounds


if __name__ == "__main__":
    assert __debug__
    Q = Fraction(68, 100)
    assert 2 * Q**625 / (1 - Q**51) < Fraction(1, 10**98)
    ctx.prec = 220
    run(16384, "theta" not in sys.argv)
