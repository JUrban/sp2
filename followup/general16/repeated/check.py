"""Exact constants in Section 4 and rational approximations to Remark 5."""

from fractions import Fraction as Q
from math import gcd


def moments(d):
    # Polynomial in x = 4 times the unit-sphere cosine, in increasing order
    coef = [1]
    for root in (1, -Q(39, 5), 0, 1, -1, 2, -2):
        new = [Q(0)] * (1 + len(coef))
        for j, a in enumerate(coef):
            new[j] -= root * a
            new[j + 1] += a
        coef = new
    assert sum(a * 4**j for j, a in enumerate(coef)) == 25488
    assert sum(a * (-3) ** j for j, a in enumerate(coef)) == 18432 // 8
    b = Q(0)
    m = Q(1)
    for j in range(0, len(coef), 2):
        b += coef[j] * m
        m *= Q(16 * (j + 1), d + j)
    return b


def cap():
    assert moments(16) == Q(136, 15)
    b = moments(15)
    assert b == Q(18304, 1425)
    bound = (25488 + 18432) / b
    assert bound == Q(3911625, 1144)
    nmax = int(bound)
    assert nmax == 3419
    level = 1 + (nmax - 4320) / Q(24576, 5)
    assert level == Q(20071, 24576)
    print("mean", b, "contact bound", bound, "floor", nmax, "density ratio", level)


def examples():
    # The two limiting phases have distance more than 1/16 from both ends.
    assert Q(591, 100) ** 2 < 35 < Q(592, 100) ** 2
    for g in (Q(591, 100), Q(592, 100)):
        for phase in (Q(35, 4), Q(35, 4) + 1 - g):
            assert Q(1, 2) + Q(1, 16) < phase % 1 < 1 - Q(1, 16)
    p, m = 6, 1
    print("periodic approximations to the example in dimension one")
    for step in range(2, 7):
        p, m = 6 * p + 35 * m, p + 6 * m
        assert p * p - 35 * m * m == 1
        g = Q(p, m)
        assert 4 < g < 6
        # Select whole blocks in the period 8m. The integer offsets give
        # differences in 2Z. The two other pair types are controlled jointly.
        rem = [(4 * p * k % m) for k in range(m)]
        signed = [r if r * 2 <= m else r - m for r in rem if min(r, m - r) * 32 <= m]
        den = m // gcd(m, 4)
        assert len(signed) == (2 * (den // 32) + 1) * gcd(m, 4)
        spread = Q(max(signed) - min(signed), m)
        assert spread <= Q(1, 16)
        for t in (g, g - 2):
            assert 4 <= t * t
            assert (4 * m * t).denominator == 1
            base = t * t / 4 % 1
            assert Q(1, 2) <= base - spread and base + spread <= 1
        density = Q(3 * len(signed), 8 * m)
        assert abs(density - Q(3, 128)) <= Q(3, 8 * den)
        print("offset", g, "period", 8 * m, "sites", 3 * len(signed), "number density", density)


if __name__ == "__main__":
    cap()
    examples()
