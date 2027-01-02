"""Contraction constants in finite.tex using integer and rational operations."""

from fractions import Fraction as Q


def check():
    a, b = Q(51, 50), Q(1, 8)
    mean = Q(1, 6) - (2 * b + a * a) / 6 + (b * b + 2 * b * a * a) / 4 - a * a * b * b
    assert 4320 * mean == Q(18468, 1000)
    assert (4 - a * a) * (4 - b) ** 2 <= 45
    lo = Q(1, 6) - Q(1, 32)
    hi = 2 * (Q(1, 6) + Q(1, 32))
    assert lo == Q(13, 96) and hi == Q(19, 48)
    assert hi + Q(1, 16) < 1 and hi * a < Q(92, 100)
    for t in (lo, hi):
        assert 1 - 2 * t * a + Q(401, 100) * t**2 <= Q(91, 100) ** 2
    mult = 1 + Q(45 * 3 * 2 * 5 * 2 * 4321, 17)
    assert mult < 10**6
    factor = 10**6 * Q(92, 100) ** 180
    assert factor < 1
    print("base coefficient", mult, "iteration factor at most", float(factor))


if __name__ == "__main__":
    check()
