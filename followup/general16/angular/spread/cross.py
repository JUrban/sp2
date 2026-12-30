"""Test the opposite assumption with an upper bound on the determinant."""

from math import comb, isqrt
from fractions import Fraction


def branch(m, h, left, right, cost, depth=0):
    # Units of .000000001 in this test. All bounds round up for products.
    free = m - 17 - h
    used = h * (2 * left - 4) ** 2
    if used > cost:
        return 1
    assert free > 0
    z = 10**9
    d = (cost - used) * z * z / free
    a = isqrt(d.numerator // d.denominator) + 1
    bound = (2 * right - 4 + Fraction(a, z)) / left
    if (m * Fraction(m * (m + 24), 64) ** 8 * bound**free) < comb(h + 5, 5):
        return 1
    assert depth < 19
    middle = (left + right) / 2
    return branch(m, h, left, middle, cost, depth + 1) + branch(
        m, h, middle, right, cost, depth + 1
    )


def rows(m, cost, a=Fraction(47, 20), b=Fraction(12, 5)):
    return sum(branch(m, j, a, b, cost) for j in range(m - 16))


def check():
    assert __debug__
    for m, T, R in [(90, 636, 520), (110, 640, 548), (87, 645, 500)]:
        S = 405 if m == 87 else 400
        ratio = Fraction(4 * T, S) - 4
        cost = Fraction(R, 10000) ** 2 * Fraction(400, S) ** 2 * m * (m - 1)
        print(m, T, S, "boxes", rows(m, cost, ratio, ratio))
    print("uniform boxes", rows(100, Fraction(99, 4)))
    for a, l in ((Fraction(3, 5), 63), (Fraction(31, 50), 59)):
        total = 0
        for m in range(l + 1, 101):
            cost = a * (m - l)
            if l == 59:
                total += rows(m, cost, Fraction(59, 25), Fraction(59, 25))
            else:
                total += rows(m, cost)
        print("affine", a, l, "boxes", total)
        # Compare with subset mean from m=101 until strictly increasing and positive.
        start, den = (100, 400) if l == 63 else (90, Fraction(250**2, 13**2))
        for m in range(101, 201):
            assert m >= start and Fraction(m * (m - 1), den) > a * (m - l)
        assert Fraction(400, den) > a
    print("passed")


if __name__ == "__main__":
    check()
