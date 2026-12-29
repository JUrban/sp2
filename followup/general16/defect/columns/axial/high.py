"""Radial coefficients using Taylor inequalities on distance intervals."""

from fractions import Fraction as F
import math


def arc(d, r):
    return (2 - (d - r) ** 2) / (2 * r * d)


def lower(l, h, r):
    # The sole critical point of arc is a maximum.
    a = min(arc(d, r) for d in (l, h))
    if a <= 0:
        return F(0)
    assert a < 1
    v = F(1)
    w = F(0)
    for k in range(4):
        w += 4 * v / ((15 + 2 * k) * (17 + 2 * k))
        v *= a * (2 * k - 13) / (4 * (k + 1))
    # sqrt(2a) >= floor(1e12 sqrt(2a))/1e12
    b = F(math.isqrt(2 * 10**24 * a.numerator // a.denominator), 10**12)
    return 2**20 * b * a**8 * w * l * r * 113 / (355 * math.comb(14, 7))


def expo(x, n):
    t = F(1)
    for k in range(n, 0, -1):
        t = 1 + x * t / k
    return t


def check():
    for k in range(4000, 5400):
        d = F(k, 1000)
        e = F(k + 1, 1000)
        y = F(131, 10) * lower(d, e, F(19, 5)) + F(55, 100) * lower(d, e, F(93, 20))
        w = F(math.isqrt(k * 10**21), 10**12)
        assert w * w <= d
        assert y * d**7 * w * expo(d * F(136, 25), 90) > 2500000, k
    print("Both radial coefficients passed on 1400 intervals")
    assert (14 - F(1365, 100)) * expo((F(136, 25) - F(121, 72)) * F(7, 5), 12) > 41
    assert F(".55") * F(".979") > F(".48") + F(".058")
    assert F(".55") ** 2 * 43 * 14 / (4 * 4320 * F(".058")) < F(".182")
    assert 2200 + F(".55") * 14 < 4320 * F(".52")
    assert (
        F(".356")
        + F(".194")
        + F(".127") * F("1.5")
        + F(".0084")
        + F(".015")
        + 5 * F(".55") * F("6.6") * 14 / 4320
    ) * (1 + F(1, 10**13)) < F(".823")
    print("Tail, angular and endpoint inequalities passed")


if __name__ == "__main__":
    assert __debug__
    check()
