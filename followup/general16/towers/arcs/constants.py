"""Small rational check for the disk and angle inequalities in arcs.tex."""

from fractions import Fraction as F
from math import factorial
from itertools import product


def atan(t, terms):
    return sum((-1) ** i * t ** (2 * i + 1) / (2 * i + 1) for i in range(terms))


def pi(terms):
    return 16 * atan(F(1, 5), terms) - 4 * atan(F(1, 239), terms + 1)


def q(t):
    return F(t, 10**8)


rt, rt3 = q(141421356), q(173205080)
one = q(1)
assert rt**2 < 2 < (rt + one) ** 2 and rt3**2 < 3 < (rt3 + one) ** 2
r, s = q(70710679), q(104201077)
assert 2 * r**2 > 1 and s**2 > F(5, 2) - rt
assert 2 * s < F(2085, 1000) and r + s < F(7, 4)
p, P = q(314159265), q(314159266)
assert p < pi(12) < pi(13) < P


def cos_low(deg):
    x = deg * P / 180
    assert 0 < x < 2
    return sum((-1) ** i * x ** (2 * i) / factorial(2 * i) for i in range(8))


def angle(a, b, d2, deg):
    u = max((x * x + y * y - d2) / (2 * x * y) for x, y in product(a, b))
    assert u < cos_low(deg)
    print("minimum angle >", deg, "degrees")


def cap(a, b, d, upper):
    # Upper bound by horizontal sections, or zero.
    assert upper >= 0
    assert a + b <= d or (upper**2 > F(16, 9) * (2 * a * b / (a + b)) * (a + b - d) ** 3)


cap(s, s, F(2), F(34, 1000))
# L(s,s,2) = 2*s^2*atan(h)-2*h, h=1-r exactly
lo = 1 - (rt + one) / 2
hi = 1 - rt / 2
low = 2 * (1 + lo**2) * atan(lo, 8) - 2 * hi
high = 2 * (1 + hi**2) * atan(hi, 9) - 2 * lo
assert F(32, 1000) < low < high < F(34, 1000)
bmin = p * (3 - rt - one) - 4 - 2 * high
bmax = P * (3 - rt) - 4 - 2 * low
assert F(912, 1000) < bmin < bmax < F(920, 1000)
assert F(285, 1000) < p / 4 - F(1, 2) < P / 4 - F(1, 2) < F(286, 1000)
print("repeat, pair and triple bounds pass")

A, B, C, T = (F(2), 2 * s), (rt, r + s), (rt3, 2 * s), (F(1), 2 * r)
angle(A, A, 4, 57)
angle(B, B, 2, 47)
angle(A, B, 2, 40)
angle(A, C, 3, 49)
angle(C, C, 4, 57)
for Y, d2 in [(T, 2), (B, 3)]:
    # Gives a Lipschitz bound in the radius of a triple or pair.
    assert max((x * x + y * y - d2) / (2 * x * y) for x, y in product(C, Y)) < F(82, 100)
assert F(1, 3) < (1 - F(82, 100) ** 2) * F(11, 10) ** 2
assert p / 4 > F(11, 10) * max(2 * r - 1, r + s - rt)


def z(k):
    return F(k, 1000)


rows = [
    (rt3, z(1750), 20, 8, 285, 28),
    (z(1750), z(1800), F(37, 2), 6, 263, 0),
    (z(1800), z(1860), 17, 3, 207, 0),
    (z(1860), z(1900), 15, 1, 145, 0),
    (z(1900), z(1960), 14, 0, 108, 0),
    (z(1960), 2 * s, 10, 0, 60, 0),
]
for a, b, j, h, ss, sr in rows:
    # The upper lens bounds are in thousandths and ten-thousandths.
    a1, a2 = z(ss), F(sr, 10000)
    cap(s, s, a, a1)
    cap(s, r, a, a2)
    assert (b * b - 1) / (2 * b * rt) < cos_low(45 + j)
    if h:
        assert (b * b - 1) / (2 * b) < cos_low(45 + h)
    for reserve, n in [(z(456), 4), (z(380), 6)]:
        assert a1 + 2 * (n - 1) * a2 < (reserve * j + (n - 2) * z(285) * h) / 45
        assert (a2 == 0 and h == 0) or 2 * a2 < z(285) * h / 45
    assert a1 + 6 * a2 + 2 * z(34) < z(456)
    print("singleton interval", a, b, "passes")
print("all constants pass")
