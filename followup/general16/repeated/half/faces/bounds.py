"""Rational comparisons for faces.tex. Terminating decimals denote exact values."""

from fractions import Fraction as Q

L = Q(25, 16)
H = Q(29, 16)
F = Q("14.975")
delta = Q("0.005")
target = 16 - delta
M = Q("1.02")
a0 = F - H
hal = Q(1, 2)
q = Q(7, 16)
p = Q(3, 8)


def small(q, a):
    assert q <= p
    return ((1 - q) * a - 8) / (1 - 9 * q / 4)


def cap(a, l):
    assert 0 < 2 * l <= a
    return (1 / l + 1 / (a - l)) / 4


def forced(D, Z, R):
    return R + 3 * (D + delta + Q(Z, 2))


def budget(D, Z, R):
    return D + delta + Q(Z, 2) + 3 * R / 8


def basics():
    assert (target - 4) / 4 > 2
    assert target - Q(".75") - Q(".125") > F
    assert 1 / (4 * (target - 1 - Q(".125") - 1)) < Q(".02")
    assert a0 == Q("13.1625")
    assert a0 * (1 + Q(7, 32)) > 16
    assert 8 * Q(16, 18) + 8 * Q(16, 30) < a0
    a = Q(1549, 256)
    assert a + Q(48, 7) < a0
    for R, Z, D in [(L, Q(1), 0), (H, hal, Q(".25"))]:
        limit = a + 8 + 2 * R / 3 + 3 * Z / 4 + D + 1 / (3 * (a0 - 8))
        print("exceptional case, upper mass", limit)
        assert limit < target
    for i in [1, 2, 3]:
        z = Q(i, 8)
        f = Q("14.9")
        even = f - (3 + 4 * (1 - z) / (1 + z)) * (16 - f)
        result = (1 - 7 * z / 3) * even + 4 * z * f / 3
        assert result > 8
        print("kernel fraction", z, "signed bound", result)


def aligned():
    a = F - L
    assert a > Q(40, 3)
    b = forced(0, Q(1), L)
    assert a - b / p > 4
    for r in [Q(1), Q(17, 16), Q(5, 4)]:
        a = F - r
        b = forced(0, Q(1), r)
        assert p * (10 * a - 128) > b
        if r <= Q(17, 16):
            assert a - b / q > 8
            print("at R", r, "universal mass at least", a - b / q)
    a = F - Q(3, 2)
    assert 10 * a - 128 > Q(3, 2)
    assert a - 3 > 8


def single():
    z = hal
    for x in [Q(0), Q(1, 4)]:
        lo = small(x, a0)
        assert cap(a0, lo) < Q(".087")
    d = Q(".087")
    assert target - z - d > Q("15.3125")
    a = target - z - d - L
    assert a > Q("13.84")
    assert Q(240, 1024) * (a - 8) > d + delta + (L + z) / 2
    v = small(Q(1, 4), a)
    assert v > Q("5.4")
    upper = Q("14.4") - v / 32
    assert Q("14.4") - Q("5.4") / 32 < target - d - L
    assert upper < target - d - z - 1 and upper < target - d - L
    w = a - (forced(d, z, L) - (a / 3 + v / 6) / 4 - 56 * v / 512) * 512 / 112
    assert w > 10
    print("isolated factor, universal mass at least", w)
    # The pair inequality has a concave left-minus-right as a function of d.
    for x, start in [(p, Q(".294")), (q, Q(".25"))]:
        for d in [start, M]:
            a = target - d - z - H
            assert x * (a - 2 / d) / 2 > budget(d, z, H)
    a = target - Q(".294") - z - H
    v = small(p, a)
    assert v > Q("2.34") and cap(a, v) < Q(".13")
    d = Q(".13")
    assert target - z - d > Q("15.3125")
    a = target - d - z - L
    v = small(p, a)
    assert a > Q("13.8") and v > 4
    assert p * (a / 6 + v / 12) > budget(d, z, L)
    assert p * (Q("13.8") / 6 + Q(4, 12)) > budget(d, z, L)
    d = Q(".25")
    a = target - d - z - H
    assert a > Q(40, 3)
    assert p * a > forced(d, z, H)
    a = target - d - z - L
    assert p * (10 * a - 128) > forced(d, z, L)
    # The 15/32 run and pair tests meet near .219.
    x = Q(15, 32)
    for d in [Q(".219"), Q(".25")]:
        a = target - d - z - L
        assert x * (a - 2 / d) / 2 > budget(d, z, L)
    d = Q(".219")
    assert x * (target - d - z - L) / 6 > budget(d, z, L)
    for d in [Q(".23"), Q(".25")]:
        a = target - d - z - L
        assert q * (a - 2 / d) / 2 > budget(d, z, L)
    d = Q(".23")
    for r, z0 in [(Q("1.25"), z), (L, Q(0))]:
        a = target - d - z0 - r
        assert q * a / 6 > budget(d, z0, r)
    a = target - d - z - L
    w = a - 16 * (budget(d, z, L) - q * a / 6)
    assert w > 12
    print("large character, universal mass at least", w)


def both():
    assert min(small(x, a0) for x in [Q(0), Q(1, 4), p]) >= Q("1.45")
    assert cap(a0, Q("1.45")) < Q(".194")
    assert target - 3 * Q(".194") > Q("15.3125")
    a = target - 3 * Q(".194") - L
    assert a > Q("13.85")
    assert min(small(x, a) for x in [Q(0), Q(1, 4), p]) >= Q("4.2")
    assert 3 * cap(a, Q("4.2")) < Q(".26")
    d = Q(".26")
    assert p * (target - d - L) / 6 > budget(d, 0, L)
    a = target - d - L
    assert a > Q("14.17") and small(Q(1, 4), a) > 6
    assert 3 * cap(a, Q(6)) < Q(".217")
    assert target - Q(".217") - L > Q("14.4") - Q(6, 32)
    # q >= 7/16. Upper bound T per rotating group implies D<=2T.
    start = Q(".43")
    split = Q(".68")
    assert target - split > Q("15.3125")
    margin = q * (target - start - L) / 6 - budget(start, 0, L)
    print("run test at .43, margin", margin)
    assert margin == Q(1, 12800)
    for lo, hi, r, l in [(start, split, L, Q("3.8")), (split, M, H, Q("1.45"))]:
        a = target - hi - r
        assert min(small(x, a) for x in [Q(0), Q(1, 4), p]) >= l
        assert cap(a, l) < 2 / (target - lo - r - 2 * budget(lo, 0, r) / q)
        for d in [lo, hi]:
            result = d * (target - d - r - 2 * budget(d, 0, r) / q)
            print("D", d, "R ceiling", r, "gap", result - 4)
            assert result > 4


if __name__ == "__main__":
    basics()
    aligned()
    single()
    both()
