"""Rational endpoint checks for the inequalities in the common-contact and projected cases."""

from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable assertions")

lo = F(17320508, 10**7)
hi = F(17320509, 10**7)
assert lo**2 < 3 < hi**2
d = lo - 1
a = F(8, 3)
# Sections 3 and 4
assert a - lo < 1 and 1 + lo > a
assert 12 * (d / 2) ** 2 + 2 * (d / 2) + 1 - 3 > 0
assert 12 * F(5, 12) ** 2 + F(5, 12) + F(1, 2) - 3 == 0
p = d / 2
u = F(49, 20)
assert u > 2 * F(5, 12) + F(3, 2)
assert -2 * (u - 1 - p) + 14 * p + 2 > 0
# Increasing in p at this a
assert u * u + (u - 1 - p) ** 2 + 7 * p**2 + 2 * (p + F(1, 2)) - 4 * u > 0
assert d > u - lo and F(5, 12) < F(1, 2)
assert (a + 1) / 3 > a - lo and (4 - lo) / 4 < F(2, 3)

# Section 5
assert a - lo < 1 and lo - (a - lo) > F(1, 2)
assert 3 * lo / 2 > F(5, 2)
assert F(9, 4) + d * d + (1 + lo / 2) ** 2 / 4 > 6 * hi - F(27, 4)
assert 5 * (a - lo / 2 - 1 - d / 2) < 3 * lo / 2
assert 6 * (3 * a / 4 - 1) - 1 - 7 * d / 2 < a
assert 4 * F(5, 6) < 2 * lo
assert 2 * d > a - lo and a - 1 - 2 * d < d / 2


# Section 8
def delta(u, k):
    return 24 - 4 * u * u - k * (1 + u) ** 2 - (36 - k) * (u + F(268, 1000)) ** 2


u = F(-1, 5)
assert 36 * (1 + u) ** 2 < 24 - 4 * u * u
assert 72 + 80 * F(-2, 3) > 0 and (lo - 3) / 2 > F(-2, 3)
assert 2 - lo < F(268, 1000)
assert delta(F(31, 100), 8) > 0 and 80 * u + 2 * 8 + 56 * F(268, 1000) > 0
assert delta(F(83, 200), 4) > 0
assert (F(583, 100) - 3) ** 2 > 8
z = F(562, 100)
c = 2 * z - (z + 1) / 4 - 3 * (z - 1) / 2 + F(6, 64) + F(18, 32) + F(27, 20)
assert (z - F(15, 8)) ** 2 - 3 * c == F(1651, 40000)
assert 2 * (z - F(15, 8)) > F(3, 4)
assert 23 + 13 * (2 - lo) ** 2 < 24
print("Rational endpoint checks passed.")
