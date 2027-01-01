"""Exact angular constants for vertices carrying nonintegral products."""

from fractions import Fraction as F
from math import comb, isqrt

if not __debug__:
    raise SystemExit("Assertions required")


def add(a, b):
    v = [F(0)] * max(len(a), len(b))
    for p in (a, b):
        for i, x in enumerate(p):
            v[i] += x
    return v


def mul(a, b):
    r = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def shift(P, t):
    return [
        sum(c * comb(i, j) * t ** (i - j) for i, c in enumerate(P) if i >= j) for j in range(len(P))
    ]


def value(P, t):
    return sum(c * t**i for i, c in enumerate(P))


def positive(a):
    # Polynomial in t, expanded in the zonal basis P_i^16(t/4).
    p = [[F(1)], [F(0), F(1, 4)]]
    for j in range(1, len(a) - 1):
        p.append(add(mul([0, F(2 * j + 14, 4 * (j + 14))], p[-1]), mul([F(-j, j + 14)], p[-2])))
    r = [None] * len(p)
    for i in reversed(range(len(p))):
        r[i] = a[i] / p[i][i]
        a = add(a, mul([-r[i]], p[i]))
    assert min(r) >= 0 and not any(a)
    return r


g = F(103, 13)
J = [0, 4, 0, -5, 0, 1]


def cap(a, c, l, q, hmax):
    # Sum per edge at a marked endpoint after reallocation.
    T = mul([a * g, 1, -a], J)
    D = value(T, 4)
    f = shift(T, 3)
    assert f[0] < c and f[1] < l
    assert sum(max(F(0), v) for v in f[2:]) < q
    assert f[1] + sum(min(F(0), i * v) for i, v in enumerate(f[2:], 2)) > 0
    assert sum(f) == D
    print("a", a, "payment", D, "Taylor", list(map(str, f)))
    assert 7 * (360 + 120 * (9 - g) * a) < 2880
    if hmax == 6:
        assert 6 * c + F(l, 9) + F(q, 81) < D
    if hmax == 7:
        assert 7 * f[0] == D
    n = 10**9
    for h in range(2, min(hmax, 8)):
        x = (F(isqrt((9 + h * (8 - h)) * n * n) + 1, n) - 3) / h
        y = F(isqrt(8 * h * (h + 1) * n * n) + 1, n) - 3 * h
        u = q
        if hmax == 6 and h == 5:
            assert x < F(38, 100)
            u = 820
            assert sum(max(0, v) * F(38, 100) ** i for i, v in enumerate(f[2:])) < u

        # The second branch only needs checking at the upper endpoint
        # and at the switch, where it equals the first.
        def second(s, u=u, h=h):
            return l * s + u * (8 - h - 6 * s + s * s) / (h + 1)

        v = h * c + max(l * x + u * x * x, second(y), second(y - F(1, n)))
        assert v < D
        print(" h", h, "bound below", v // 1 + 1)
    print(" h=1 strict until opposite")


def price():
    # m <= 79 up to 2/3, and m < 156 throughout.
    for z, b, n in [
        (F(39, 439), F(239, 512), 54),
        (F(1, 7), F(4, 11), 80),
        (F(1, 5), F(3, 10), 156),
    ]:
        c = (2 * b - z) / 15 - b * b * z
        assert c > 0 and 2 * b - z > 0 and b * b - 2 * z * b + F(3, 17) > 0
        ratio = (1 - z) * (1 + b) ** 2 / c
        print("cubic at", z, "value", ratio)
        assert ratio <= n and (n == 156 or ratio < n)
    for a, t, r, M in [
        (F(3, 25), 0, 1, 156),
        (F(39, 532), F(279, 500), F(2, 3), 79),
        (F(1, 25), F(313, 1000), F(39, 100), 53),
    ]:
        # Use the constant 10.9 and a fifth-degree lower Taylor sum
        # for the exponential in the tangent lower bound.
        def allowance(s, a=a):
            return 1 + a * s - a * g / s

        if t:
            assert allowance(t) < 0

        def price_at(s):
            z = (2 if s >= F(9, 10) else F(21, 10)) * (s - F(9, 10))
            e = 1 + z * (1 + z / 2 * (1 + z / 3 * (1 + z / 4 * (1 + z / 5))))
            return max(F(109, 10), F(233, 10) * e)

        for i in range(2001):
            lo = F(i, 2000)
            hi = lo + F(1, 2000)
            if lo >= r:
                break
            assert price_at(lo) > M * allowance(min(hi, r))
        for i in range(int(r * 2000), 2000):
            assert price_at(F(i, 2000)) > (24 if a == F(1, 25) else 55) * allowance(F(i + 1, 2000))
        print("charge covered up to", r, "shared neighbors", M)


def main():
    for T in (J, mul([0, 1], J), mul([-g, 0, 1], J)):
        print("zonal", list(map(str, positive(T))))
    assert positive(mul([0, 1], J))[0] == F(4, 3)
    cap(F(3, 25), 345, 821, 1024, 6)
    cap(F(39, 532), 351, 868, 1237, 7)
    cap(F(1, 25), 355, 902, 1392, 8)
    price()
    print("All checks passed")


if __name__ == "__main__":
    main()
