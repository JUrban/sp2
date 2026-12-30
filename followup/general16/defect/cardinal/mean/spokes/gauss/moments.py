"""Arithmetic of the inward cone. No numerical packages needed."""

from fractions import Fraction as F
from math import prod


def moment(m, n):
    """E s_0^(2m) s_1^(2n) on the radius two sphere."""
    a = prod(range(1, 2 * m, 2)) * prod(range(1, 2 * n, 2))
    b = prod(range(16, 16 + 2 * (m + n), 2))
    return F(a * 4 ** (m + n), b)


def mixed(m):
    # E T^(2m) W² for T=s0, W=h*s0+sqrt(1-h²)*s1, constant and h² coefficients
    return (moment(m, 1), moment(m + 1, 0) - moment(m, 1))


def cone():
    gamma, d, R = F(1, 25), F(1, 50), 100
    assert moment(1, 0) == F(1, 4)
    assert mixed(1) == (F(1, 18), F(2, 18))
    assert mixed(2) == (F(1, 30), F(4, 30))
    c = mixed(1)[0] ** 2 / mixed(2)[0]
    assert c == F(5, 54) and (c - gamma / 4) / 2 > gamma
    assert gamma > d and 2 * R * (gamma - d) >= 4 - d * d
    print("mixed moments", mixed(1), mixed(2))
    print("inward contact", R, d, gamma)


def shells():
    for k in (6, 8):
        t2, t4, t6 = tuple(moment(j, 0) * k**j for j in (1, 2, 3))
        tf = t6 - 5 * t4 + 4 * t2
        span = mixed(2)[0] * k**2 - 4 * mixed(1)[0] * k
        assert span == F(k, 18) * (F(12 * k, 20) - 4)
        assert tf > 0 and (span > 0) == (k >= 8)
        print("shell", k, "moments", t2, t4, t6, "radial", tf, "transverse", span)
        if k == 6:
            assert tf == 12 and tf * 4320 / (2 * 9 * 8 * 5) == 72


if __name__ == "__main__":
    cone()
    shells()
