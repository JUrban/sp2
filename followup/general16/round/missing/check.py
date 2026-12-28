#!/usr/bin/env python3
"""Finite arithmetic for One missing neighbor in dimension sixteen."""

from fractions import Fraction as Q
from math import isqrt, comb

assert __debug__

# Support in the 280 links and passage from a predictor to a new one
# c + sqrt((1-c^2)/5) >= 1 when 1-c^2 >= 5(1-c)^2.
# The difference factors as (1-c)(6c-4).
assert Q("0.79") > Q(2, 3)
assert 4 * Q("0.79") ** 2 < Q("2.5")


def less(lhs, k, b, rhs):
    """Test lhs - k*sqrt(b) < rhs."""
    assert k > 0 and b >= 0
    return lhs < rhs or (lhs - rhs) ** 2 < k * k * b


assert less(Q("11.4"), 2, Q("7.4"), 6)
assert less(4 + 4, 4, Q(4, 6), 6)

# Polarization coefficients in (b.s)^2(w.s)^2 and (b.s)^2(w.s)^4.
# Coefficients multiply q or q^2 in one term, and (b.w)^2 or q (b.w)^2 in the other.
assert (360 * 2 // comb(4, 2), 360 * 4 // comb(4, 2)) == (120, 240)
assert (360 * 3 // comb(6, 2), 360 * 12 // comb(6, 2)) == (72, 288)
assert Q(72, 120) == Q(3, 5) and Q(3, 5) * 8 > 4
# B^2+15(2-B)^2-16=(B-1)(16B-44)
assert 16 * Q(3, 2) < 44

for q in range(8, 15, 2):
    rows = []
    for m in range(3, q // 2 + 1):
        values = []
        for d in (0, 1):
            t = 32 * q - 15 * m * m + 2 * m * d - 15 * d * d
            assert t == (15 * m - d) ** 2 - 16 * (14 * m * m + (m - d) ** 2 - 2 * q)
            values.append(t)
            if t < 0 or isqrt(t) ** 2 != t:
                continue
            for sign in (-1, 1):
                B = Q(15 * m - d + sign * isqrt(t), 16)
                assert B**2 + 14 * (m - B) ** 2 + (m - d - B) ** 2 == 2 * q
                assert not m < 2 * B < m + 1
        if max(values) >= 0:
            rows.append(tuple(values))
    print("q =", q, rows)


def sixth(x):
    return x * x * (x * x - 1) * (x * x - 4)


assert all(sixth(j) % 360 == 0 for j in range(360))
assert all(j**4 % 16 == j % 2 for j in range(16))
assert sixth(Q(1, 2)) == Q(45, 64)
assert sixth(Q(3, 2)) == -7 * Q(45, 64)
for q in range(8, 15, 2):
    assert 360 * q**3 - 5 * 360 * q**2 + 4 * 540 * q == 360 * q * (q - 2) * (q - 3)
assert all((N - 8) * 45 % (360 * 64) for N in range(0, 2161, 16))
print("Rational frame equations and single exceptional line obstruction pass.")

# Start at the range from Lemma 5. Advance only after checking dependencies.
aa = ah = Q("7.4")
seen = {4}
for q, new_aa, new_ah in [(6, 10, 8), (8, 12, 10), (10, 16, 14), (12, 0, 0), (14, 0, 18)]:
    if q == 6:
        assert q + 4 - 2 * Q("1.3") <= min(aa, ah)
    else:
        assert aa >= q + 2 and ah >= q
    seen.add(q)
    assert aa >= q and set(range(4, q + 1, 2)) <= seen
    if new_aa:
        assert new_aa > q and new_aa % 2 == 0
        # The input a is strictly below this endpoint.
        assert (new_aa + 4 - (q + 2)) ** 2 <= 4 * new_aa
        aa = new_aa
    if new_ah:
        assert aa >= q + 2
        assert less(new_ah + 4, 4, Q(new_ah, 6), q + 2)
        ah = new_ah
    print("J", q, "AA", aa, "AH", ah)

for a in (0, 12):
    assert less(a + 4, 4, Q(a, 6), ah)
    assert less(a + 16, 8, Q(a, 6), ah)
assert 4 + Q(1, 100000) - Q(18, 10) * 3 < 0
print("HH through 12 and uniform covering test pass.")
