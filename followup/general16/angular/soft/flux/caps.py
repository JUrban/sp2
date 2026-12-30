"""Rational checks for the second angular polynomial and price."""

from fractions import Fraction as Q
from math import isqrt


def upper(q):
    m = 10**10
    a = Q(1 + isqrt(q * m * m), m)
    assert a * a > q
    return a


if __name__ == "__main__":
    assert __debug__
    for i in range(7):
        assert (3 + i) ** 2 * ((3 + i) ** 2 - 1) * ((3 + i) ** 2 - 4) == sum(
            a * i**j for j, a in enumerate((360, 942, 949, 480, 130, 18, 1))
        )
    assert 949 + 480 + 130 + 18 + 1 == 1578
    for m in range(2, 8):
        d = upper(8 * m * (m + 1)) - 3 * m
        e = (upper(9 + m * (8 - m)) - 3) / m
        for t, w in [(d, d * d / m), (e, e * e)]:
            assert 360 * m + 942 * t + 1578 * w < 2700
    assert 4 * 12 > Q(69, 10) ** 2
    assert Q(2700, 5760) * Q(61, 130) < Q(3, 13)
    # Weighted payment on 6 < s < 8.
    assert 1440 * Q(314, 100) * Q(288, 10**6) * Q(13, 12) > Q(7, 5)
    print("Cap below 2700 before factors, price above 7/5 before gain")
