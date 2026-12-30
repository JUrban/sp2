"""Rational margins for a packing containing both full and deficient contact stars."""

from fractions import Fraction as Q
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions")

eps = Q(1, 10**6)
N = 9000
M = 410000000
# Coefficients of q at d=4+t and q at d=6-h.
q = [Q(1), -Q(103, 100), Q(17, 40), -Q(1, 8), Q(9, 400)]
p = [
    sum(a * comb(i, j) * 2 ** (i - j) * (-1) ** j for i, a in enumerate(q) if i >= j)
    for j in range(5)
]
assert p[:2] == [0, Q(11, 100)]


def remainder(q):
    return sum(abs(y) * eps ** (j - 1) for j, y in enumerate(q) if j >= 2)


r = [sum(a * b for i, a in enumerate(q) for j, b in enumerate(q) if i + j == k) for k in range(9)]
assert -r[1] - remainder(r) >= Q(2059, 1000)
c = Q(11001, 100000)
assert p[1] + remainder(p) < c
print("q coefficients", *q)
print("q reversed", *p)
g = c * c + c * eps**3 / 8
F = 2 * c + eps**3 / 16 + N * eps * g
assert F < Q(1101, 5000) and g < Q(13, 1000)
assert M * c * c * eps**2 < 280
assert 4 * (Q(49, 20) + eps) < 10 and Q(49, 20) ** 2 > 6
H = 2560 + Q(1536 + 64 * N, 10**5)
Y = (5 * N + 2 * 1024 * 10) * eps
assert H < 2566
assert 280 * (1 - 2 * eps) * Q(2059, 1000) > 576
good = 576 - Q(1101, 5000) * 2566
bad = Q(1, 64) - 560 * eps - Q(1101, 5000) * Y - M * eps**2 * Q(13, 1000)
print("Compression ceilings", H, Y)
print("Certified margins", good, bad)
assert good > 9 and bad > Q(1, 2000)
assert 75 > Q(4320, 64)
