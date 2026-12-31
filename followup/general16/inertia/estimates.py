"""Rational verification of all scalar estimates for the radius-six proof."""

from fractions import Fraction as Q
from math import isqrt


def root(x, scale=10**8):
    n = isqrt(x.numerator * scale**2 // x.denominator)
    return Q(n, scale)


def root_up(x):
    return root(x) + Q(1, 10**8)


def expneg(x, n=72):
    # Upper bound on exp(-x) by the reciprocal of the Taylor sum for exp(x).
    # Integers in Horner's rule.
    a, b = x.numerator, x.denominator
    assert a >= 0
    s, t = 1, 1
    for j in range(n, 0, -1):
        t *= j * b
        s = t + s * a
    return Q(t, s)


def small_exp(x, n=24):
    assert 0 <= x <= 1
    v = 1 / (1 - x / (n + 1))
    for j in range(n, 0, -1):
        v = 1 + x * v / j
    return v


pi0 = Q("3.14159")
pi1 = Q("3.14160")
lam = Q("7.68")
budget = Q(11, 10**6)


def theta():
    q = Q("0.21")
    assert expneg(pi0 / 2) < q
    a = 1 + 2 * q**4 / (1 - q**4)
    d = 8 * q**4 * (1 + q**4) / (1 - q**4) ** 3
    assert a < Q("1.01") and d < Q(".02")
    b = 2 * q / (1 - q**8)
    angle = Q("8.04")
    assert 4 * b / q < angle
    assert (2 / pi1) * 4 * 2 / (a * (1 + b * b)) > 2
    # (1+pi) (v^-2 + v^-4 / 2) <= 10 exp(4 pi y) for y>=1/2.
    assert (1 + pi1) * (Q(1, 4) + Q(1, 32)) < 10
    front = (Q(2, 15) * (pi1 / 2) ** 2 + (pi1 / 2) ** 4 / 18) * 64 * angle**3
    print("small y prefactor <=", float(front), "< 24000")
    assert front < 24000
    rate = pi0 * root(6)
    assert rate > lam
    a = (
        16384
        * 24000
        / pi0
        * root_up(Q(3, 8)) ** 7
        * small_exp(49 / (12 * rate))
        * root_up(2 / (6 * root(6)))
    )
    print("Gaussian integral prefactor <=", float(a), "< 2600000")
    assert a < 2600000
    large = (163840 / pi0) * 6**7 * expneg(34 * pi0 - 6 * lam, 144) / (2 * pi0 * 34)
    print("large y prefactor <=", float(large), "< 1")
    assert large < 1 and 7 / Q(6) + lam < 12 * pi0


def marked():
    assert pi0**2 * 36 / 8 > 44
    assert 2**16 * expneg(Q(44 * 5)) < Q(1, 2)
    assert 2 * 4**16 * expneg(Q(44 * 4)) < Q(1, 1000)
    a = (pi1 * small_exp(Q(1)) / 8) ** 8 * 16 * Q("1.001")
    print("marked ball prefactor <=", float(a), "< 28")
    assert a < 28
    b = 28 * 2700000 * 6**9 * expneg(6 * lam, 110) * (1 + 7 / (6 * lam)) / (1 - 9 / (6 * lam))
    print("marked tail <=", float(b), "<", float(budget))
    assert b < budget
    b8 = 28 * 2700000 * 8**9 * expneg(8 * lam, 144) * (1 + 7 / (8 * lam)) / (1 - 9 / (8 * lam))
    print("marked beyond eight <=", float(b8))
    assert 5 * budget + 361 * b8 < 6 * budget


def steps(n=1024):
    # Left endpoints in d, right endpoints in p.
    largest = [Q(0)] * 6
    for i in range(n):
        x = 2 + Q(6 * i, n)
        t = root(x)
        y = x + Q(6, n)
        p = (y - Q(1, 4)) ** 2 * (y - 2)
        assert p <= 361
        d = [j * t + root(36 + j * j * (x - 8)) - 6 for j in (1, 2)] + [
            t,
            t - Q(2, 3),
            2 * t - Q(8, 3),
        ]
        largest[5] = max(largest[5], p * expneg(3 * t - 4, 36))
        for j, dx in enumerate(d):
            largest[j] = max(largest[j], p * expneg(lam * dx, 36))
    print(n, "intervals, incoming costs <=", *(float(x) for x in largest))
    assert largest[0] < Q(".001")
    assert largest[1] < Q(".015")
    assert largest[2] < Q(".0001")
    assert 2 * largest[3] + largest[4] < Q(".1")
    assert largest[5] < 5
    assert 2 * Q(".001") + Q(".015") / 2 + Q(".0001") == Q(".0096")


def finish():
    ratio = 2 + Q(540**2 * 174 * 5, 768 * 4319)
    assert ratio < 80
    print("phase energy factor <=", float(ratio), "< 80")
    lower = (Q(7, 96) - 8 * root_up(80 * Q(7, 6) * budget / 4319)) / 2
    print("directional lower bound >=", float(lower), "> 0.0345")
    assert lower > Q(".0345")
    payment = 6 * budget * 80 * 96 * Q(7, 6) / 4320
    combined = (root_up(Q(".0096") + Q(1, 60)) + root_up(payment)) ** 2
    print("sum of square roots squared <=", float(combined), "< 0.0345")
    assert combined < Q(".0345")


if __name__ == "__main__":
    assert __debug__
    theta()
    marked()
    steps()
    finish()
