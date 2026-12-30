"""Standard library checks for the reversed-band estimates and the cap proof."""

from fractions import Fraction as Q
from math import comb


def add(*a):
    return [sum(r) for r in zip(*a, strict=True)]


def mul(a, x):
    return [r * x for r in a]


def times_t(a):
    assert not a[-1]
    return [Q(0)] + a[:-1]


def at(a, t):
    return sum(c * t**i for i, c in enumerate(a))


def run():
    one = [Q(1)] + [Q(0)] * 7
    z = [one, mul(times_t(one), Q(1, 4))]
    for j in range(1, 7):
        z.append(mul(add(mul(times_t(z[-1]), Q(2 * j + 14, 4)), mul(z[-2], -j)), Q(1, j + 14)))
    x = one
    for root in [1, Q(-39, 5), 0, 1, -1, 2, -2]:
        x = add(times_t(x), mul(x, -root))
    expected = [
        Q(r)
        for r in (
            "136/15",
            "272/55",
            "6936/11",
            "480/11",
            "18496/3",
            "52224/715",
            "702848/55",
            "826880/143",
        )
    ]
    assert add(*(mul(a, b) for a, b in zip(z, expected, strict=True))) == x
    assert at(x, 4) + at(x, -4) == 4320 * expected[0] and at(x, -4) == 13680
    print("zonal expansion positive, diagonal", at(x, 4), "opposite", at(x, -4))
    # Substitute t=-3-s.
    r = [
        sum(x[i] * (-1) ** j * comb(i, j) * (-3) ** (i - j) for i in range(j, 8)) for j in range(8)
    ]
    assert r[0] == 2304 and r[1] < 5357
    assert sum(max(v, 0) for v in r[2:]) < 6100
    assert r[1] + sum(j * min(0, v) for j, v in enumerate(r)) > 0
    print("coefficients at cap edge", *(str(c) for c in r))
    # Endpoint bounds for the sum of the two convex quadratics.
    for m, upper1, upper2 in (
        (2, 791288, 928204),
        (3, 632994, 797959),
        (4, 500000, 649111),
        (5, 379796, 491934),
        (6, 263763, 330303),
        (7, 142858, 166011),
        (8, 0, 0),
    ):
        a, b = Q(upper1, 10**6), Q(upper2, 10**6)
        assert m * a * a + 6 * a + m - 8 >= 0 and (b + 3 * m) ** 2 >= 8 * m * (m + 1)

        def value(t, r):
            return 2304 * m + 5357 * t + 6100 * t * t / r

        left, right = value(a, 1), value(b, m)
        print("m", m, "strict upper bounds", int(left) + 1, int(right) + 1)
        if m <= 4:
            assert max(left, right) < 13421
        assert max(left, right) <= 18432
    assert (15 + Q(232, 1000)) ** 2 > 8 * 5 * 6 - 8
    s = Q(232, 1000)
    assert 5 * 2304 + 5357 * s + 6100 * s * s < 13421
    assert (3 * 6) ** 2 > 8 * 6 * 7 - 16
    for m in [7, 8]:
        assert (3 * m) ** 2 > 8 * m * (m + 1) - 8
    assert 19 * 259 > 18432 - 13680
    # The spectral constants and product upper bound.
    c = Q(24576, 5)
    assert c == 4096 * Q(6, 5) and c - 4320 == Q(2976, 5)
    # 12q^2/(1-q^2)^2 bounds log D_0, exp(r) <= 1/(1-r).
    u = Q(1, 23**2)
    assert 12 / ((1 - u) ** 2 - 12 * u) < 14
    print("cap and spectral constants passed")


if __name__ == "__main__":
    run()
