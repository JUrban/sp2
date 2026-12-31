"""Every radial packing gauge on the band. The Blichfeldt gauge on the full spectrum."""

import positive
from radial import *


def squared(j, s):
    z = ball(s) * R.pi() ** 2
    assert 4 * z < 90 and j <= 4
    v = Poly([R(5040) * (-z) ** i / factorial(i) / factorial(i + j + 7) for i in range(m)])
    assert 2 * 5040 * 90 ** (m + 2) * 10**50 < factorial(m) * factorial(m + 7)
    return (Poly([0, z]) ** j) * v**2


def bound(P, low, high, n):
    t = (high - low) / (2 * n)
    return max(sum(abs(x) for x in P(Poly([low + (2 * i + 1) * t, t])).coeffs()) for i in range(n))


def all_radial():
    rows, t = data()
    ctx.prec = 640
    atoms = [(s, mass) for s, mass in rows if s < S]
    M = sum(u for s, u in atoms)
    assert M < 753 and 1 - t < Q(".001")
    assert len(atoms) == 2
    for j in range(5):
        tot = R(0)
        for s, u in atoms:
            P = squared(j, s)
            # Gauge <=1 everywhere, <=1/2 for y>=1, integral <=16.
            low = (
                8
                * volume()
                * sum(c * (1 + 2 ** (k + 8)) / (2 * (k + 8)) for k, c in enumerate(P.coeffs()))
            )
            outer = max(bound(P, R(2), R(4), 128), R(5040) ** 2 / (4 * R.pi() ** 2 * ball(s)) ** 7)
            tot += ball(u) * (low + 16 * outer + R("1e-44"))
        print("degree", j, "atoms", tot.str(10))
        assert tot < R((".980", ".732", ".595", ".559", ".461")[j])
    N = comb(20, 15) - comb(18, 15)
    assert 16 * M / N < Q(".9")


def discrete(A, t, x):
    c = 4**7 * factorial(7) ** 2 / (factorial(14) * R.pi())
    m = R(0)
    for s, u in A:
        if s > 2:
            continue
        y = 2 * ball(s).sqrt()
        a = (x * x + y * y - 2) / (2 * x * y)
        if a >= 1:
            continue
        assert a > 0 and a < 1
        d = 1 - a
        h = (
            c
            * R(2).sqrt()
            * sum(
                (-1) ** k
                * comb(6, k)
                * 2 ** (6 - k)
                * 4
                * d ** (k + 8)
                * d.sqrt()
                / ((15 + 2 * k) * (17 + 2 * k))
                for k in range(7)
            )
        )
        m += ball(t * u) * x * y * h
    return m


def whole():
    A, B, d = read()
    ck = positive.check
    opts = dict(rho=d, max_norm=positive.max_norm, mass=positive.max_mass)
    _, V = ck.finite(A, B, **opts)
    ctx.prec = 1024
    P = Poly(list(positive.counts.coefficients(B, V, **opts)))
    v = ck.volumes()[1]
    eps = ck.tail(positive.counts.n, ball(ck.Z) * 2) * (
        positive.max_mass + v * positive.max_norm
    ) + v * R("1e-14")
    assert eps < R("1e-9")
    p = bound(P, R(1), R(2), 32) + eps
    print("physical density", p.str(10))
    assert p < R(".01")
    a = R(".58")
    b = R(2).sqrt()
    assert a + b < 2
    n = 64
    cost = R(".01") * volume() * 256 / 9
    worst = R(0)
    for i in range(n):
        low = a + (b - a) * i / n
        high = a + (b - a) * (i + 1) / n
        x = discrete(A, rho / d, high)
        worst = max(worst, 2 * (x + cost) / low**2)
    print("fraction", worst.str(10))
    assert worst < R(".725")


if __name__ == "__main__":
    assert __debug__
    all_radial()
    whole()
    print("PASS")
