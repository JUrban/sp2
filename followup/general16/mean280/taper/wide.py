"""Rational comparisons for the wide cap at h=1/5."""

from fractions import Fraction as Q


def check():
    p = 15
    U, a, g = Q(15, 14), Q(13, 14), Q(1, 20)
    s, b, c = Q(1, p), Q(8, p), Q(4, 5)
    assert 2 - a == U
    assert (1 - g) / U**2 > c and 2 * a > (1 + g) ** 2
    for v in (a, 2):
        assert (8 * v - 4) ** 2 * a > 9 * (1 + g) ** 2 * v**3

    f0 = s * (1 - b * b)
    f1 = (1 - s) * (1 + b) ** 2
    lam = b * b - 2 * s * b + Q(3, p + 2)
    assert 2 * b - s == 1 and lam > 0 and f1 == 46 * f0
    fee = g / U * (s + b + g / U) ** 2
    assert b > Q(1, 2) and 0 < fee < f0
    print("Spherical constants", f0, f1, lam, fee)
    m = Q(75, 2)
    k = 2 * c * U
    gap = (
        f0 * m * (m - 46)
        + k * (m * (b * b + s) - (1 + b) ** 2)
        - k * k / 4 * (1 - s + 4 * b * b / lam)
    )
    assert m > 23 and gap > Q(1, 2)
    print("Cubic gap at 75/2", gap)
    rho = Q(p - 2, 2 * p) - (2 * U - 1 + g) / (4 * a)
    assert rho > Q(1, 9)
    print("Residual variance", rho)
    r = Q(8, 5)
    large = (1 - g - Q(1, 16) - 1 / r) / 9 - g / 2
    other = 2 - g * m / 2 - g * g * m / 4
    small = 2 - g * m - g * g * m / 4 - 9 * g * g * r * m / 16
    assert min(large, other, small) > 0
    print("Slacks", large, other, small)
    assert (17 * Q(1, 16) - a) * 16 == (1 - a) * 30 == 2 * U


if __name__ == "__main__":
    if not __debug__:
        raise ArithmeticError
    check()
