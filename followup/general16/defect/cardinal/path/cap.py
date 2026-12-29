"""Rational check for the absence of all paths of length three. No dependencies."""

from fractions import Fraction as Q
from math import comb

alpha = Q(22, 25)
assert Q(1732, 1000) ** 2 < 3 and Q(245, 100) ** 2 > 6 and Q(671, 100) ** 2 > 45
h = Q(5, 2) + Q(1732, 1000) - Q(245, 100)
assert h * h + Q(11, 4) > Q(671, 100) * alpha


def integral(z):
    return sum((-1) ** k * comb(6, k) * z ** (2 * k + 1) / (2 * k + 1) for k in range(7))


p = (integral(Q(1)) - integral(alpha)) / (2 * integral(Q(1)))
assert 0 < 1024 * 256 * p < Q(92, 100)
print("bad probability at most", 1024 * 256 * p)
print("strictly below 0.92")
