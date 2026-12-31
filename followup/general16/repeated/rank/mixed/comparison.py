"""Exact comparisons in the mixed-order proof. Python standard library."""

from fractions import Fraction as Q
from math import factorial, isqrt

START = Q("12.76")
TARGET = Q("15.999")
END = Q("15.6")
PRICES = ((Q(1), Q("3.77")), (Q("1.5"), Q("4.77")))


def simple():
    # A^2 <= 3 A + 6/8 for the discarded sites.
    a = TARGET - START
    assert a > 3 and a * (a - 3) > Q(6, 8)
    # Product means on the two primary rectangles of sides >=2 or on an axis.
    for j in (2, 4):
        assert (1 + Q(1, j)) * (1 + Q(j, 8)) == Q(15, 8)
    assert Q(15, 8) > 1 + Q(2, 8)
    # Two-cap norm comparison.
    a, b, z = Q(9, 8), Q(15, 8), Q(3, 2)
    t = z**2 / (a * b)
    h = (z**2 / a - a) / (b - a)
    assert t == Q(16, 15) and h == Q(7, 6)
    assert h > max(t, 1) and (h - 1) * (h - t) == t / 64
    # Vacancy estimates.
    assert Q(74, 5) / (Q(74, 5) - Q(64, 7)) < Q("2.62")
    assert Q("2.62") + 3 < Q("5.7")
    # With d(t)=1/(1+floor(1/(2t))), for t <= 1/8 the direct bound
    # pi^2(t^2+t/2) is already below one.
    assert Q(22, 7) ** 2 * (Q(1, 8) ** 2 + Q(1, 16)) < 1
    assert Q(16, 1) / (1 + Q(7, 32)) < Q(40, 3)
    print("first reduction, weighted norm and vacancy thresholds passed")


def checkerboard():
    # Extreme axes. Endpoints of the concave loss in the larger multiplicity.
    for k in (5, 6, 8, 10):
        c = Q(1, k + 1) if k % 2 else Q(1, 4) if k == 6 else min(Q(1, 6), Q(2, k + 2))
        loss = Q(3, 2 * k) if k % 2 else Q(12, 5 * k)
        assert (1 - loss) * (Q(1, 3) + c) >= Q(1, 3)
    # After clearing denominators the required inequalities in k are
    # (2k-3)(k+4) >= 2k(k+1) and (5k-12)(k+8) >= 5k(k+2).
    assert 3 * 5 - 12 >= 0 and 18 * 10 - 96 >= 0
    for r in (Q(0), Q(8, 13), Q(1)):
        a, b, d = 1 / (1 + r / 2), 1 / (1 + r / 4), Q(4, 3) / (2 - 3 * r / 4)
        assert a + min(b, d) <= Q(5, 3)
        if r == Q(8, 13):
            assert b == d
    print("checkerboard small orders and breakpoints passed")


def sine(v):
    x = Q("3.14159") * min(v % 1, -v % 1)
    return sum((-1) ** j * x ** (2 * j + 1) / factorial(2 * j + 1) for j in range(6))


def price(v, t):
    return min(sine(2 * v) / 2, (t + sine(3 * v)) / 4, t / 3)


def prices():
    def atan(n, m):
        return sum(Q((-1) ** j, n ** (2 * j + 1) * (2 * j + 1)) for j in range(m))

    assert 16 * atan(5, 6) - 4 * atan(239, 1) > Q("3.14159")
    assert 16 * atan(5, 5) - 4 * atan(239, 2) < Q(22, 7)
    assert sine(Q(1, 9)) > Q(1, 3)
    assert Q("0.86") ** 2 < Q(3, 4)
    for t, threshold in PRICES:
        print("price", t, "lower bounds on 16 times mean in .0001")
        for k in (5, 6, 7, 9, 10, 11, 12, 13, 14, 36):
            offsets = [Q(1, 6) if k == 6 else Q(0), Q(1, 3), Q(1, 2)]
            if k == 36:
                offsets = [Q(0)]
            row = [Q(16, k) * sum(price((i + a) / k, t) for i in range(k)) for a in offsets]
            print(k, *(int(v * 10000) for v in row))
            assert min(row) > threshold
            if k == 36:
                assert row[0] - Q(44, 15**2) > threshold
        for f in (START, Q("14.9")):
            lower = threshold - t * (16 - f)
            assert lower < min(f / 3, Q("0.86") * (f - Q(32, 3)), (f - Q(128, 15)) / 2)


def high_sqrt(x, scale=10**8):
    k = isqrt(x.numerator * scale**2 // x.denominator)
    u = Q(k + 1, scale)
    assert u**2 > x and u - Q(1, scale) >= 0
    return u


def b_upper(f):
    t = max(Q(0), f - Q(40, 3))
    e = (high_sqrt(1 + t**2) - t) / 2
    if f <= Q(128, 9):
        return e + 1 / (2 * (f - Q(32, 3))) + (1 / f if f <= Q(40, 3) else 0)
    if f <= Q(512, 35):
        w = f - Q(64, 7) - 2 * (16 - f)
        return 2 * e if w <= 0 else max(e, min(2 * e, 1 / (2 * w)))
    return e if f <= Q(136, 9) else Q(0)


def d_upper(f, u):
    delta = 16 - f
    ell = Q(3, 2) * max(1 / (f - Q(19, 2)), Q(2, 3) / (f - Q(32, 3)), Q(4, 5) / (f - Q(256, 25)))
    s = Q(0)
    if u <= Q("14.9"):
        s = max(v - t * delta for t, v in PRICES)
    if f >= Q("14.8"):
        mu = 1 - Q("11.4") * delta / f
        assert mu > 0
        s = max(s, (f - delta / mu) / 2)
    assert s > 0
    r = Q(9, 10)
    a, b = (3 * r**2 - 1) / (2 * r**3), 1 / (8 * r**3)
    return (2 + (a + 2 * b) * ell) / (a + b + 2 * s**2 / u)


def final_check():
    print("interval ends, number, least proved slack against 16 in .000001, place")
    den = 1000
    breaks = (12760, 13334, 14223, 14629, 14800, 14900, 15112, 15600)
    assert Q(breaks[0], den) == START and Q(breaks[-1], den) == END
    for l, h in zip(breaks, breaks[1:]):
        margins = []
        for j in range(l, h):
            f, u = Q(j, den), Q(j + 1, den)
            upper = u + b_upper(f) + d_upper(f, u)
            assert upper < TARGET
            margins.append((16 - upper, j))
        margin, where = min(margins)
        print(l, h, h - l, int(margin * 10**6), where)
    print("all 2840 intervals below", TARGET)


if __name__ == "__main__":
    simple()
    checkerboard()
    prices()
    final_check()
