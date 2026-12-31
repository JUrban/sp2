"""Rational checks for the odd order phase and vacancy estimates."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, prod
from collections import Counter


def sin_lower(u):
    v = u % 1
    x = Q(314159, 100000) * min(v, 1 - v)
    return sum((-1) ** j * x ** (2 * j + 1) / factorial(2 * j + 1) for j in range(6))


def price(u, t):
    return min(sin_lower(2 * u) / 2, (t + sin_lower(3 * u)) / 4, t / 3)


def floor4(x):
    return (x * 10000).__floor__()


def price_checks():
    # Machin's identity supplies both bounds for pi.
    def atan(n, m):
        return sum(Q((-1) ** j, n ** (2 * j + 1) * (2 * j + 1)) for j in range(m))

    assert 16 * atan(5, 6) - 4 * atan(239, 1) > Q(314159, 100000)
    assert 16 * atan(5, 5) - 4 * atan(239, 2) < Q(22, 7)
    for t, b, c in [(Q(1), Q(19, 5), Q(403, 100)), (Q(3, 2), Q(19, 4), Q(5))]:
        print("price", t, "lower bounds on 16 times mean, units 1/10000")
        for k in (5, 7, 9, 11, 13, 36):
            values = [
                Q(16, k) * sum(price((i + offset) / k, t) for i in range(k))
                for offset in (Q(0), Q(1, 3), Q(1, 2))
            ]
            if k != 36:
                assert min(values) > b
                print(k, *map(floor4, values))
            else:
                print("integral via", k, floor4(values[0]))
                assert values[0] > c
                assert c - Q(14 * 22, 7 * 15**2) > b
    assert sin_lower(Q(1, 9)) > Q(1, 3)


def bernstein(vals):
    # Evaluate p(j/n), solve triangular change from forward differences.
    n = len(vals) - 1
    cc = [Q(0)] * (n + 1)
    f = [Q(1)]
    for j in range(n + 1):
        for h, x in enumerate(f):
            cc[h] += x * vals[0]
        vals = [b - a for a, b in zip(vals, vals[1:])]
        f = [(n * a - j * b) / (j + 1) for a, b in zip([Q(0)] + f, f + [Q(0)])]
    return [sum(cc[j] * comb(i, j) / comb(n, j) for j in range(i + 1)) for i in range(n + 1)]


def combined():
    print("degree four lower bounds, units 1/10000")
    for a, b, m, v in (
        (1299, 1320, 100, -1220),
        (1320, 1410, 100, -1220),
        (1410, 1500, 150, -1925),
        (1500, 1540, 0, 500),
        (1540, 1570, 0, 710),
    ):
        samples = []
        for i in range(5):
            f = Q((4 - i) * a + i * b, 400)
            d = 16 - f - Q(1, 256)
            s = (m * f + v) / 100
            assert s > 0
            samples.append(2 * d * s**3 + f * ((d - 2) * s - min(1, s)))
        row = bernstein(samples)
        assert min(row) > 2
        print(a, b, *map(floor4, row))
    assert 13 - Q(1, 256) > Q(1299, 100)
    for a, b in [(Q(15), Q(5)), (Q(77, 5), Q(71, 10))]:
        d = 16 - a
        h = 1 - 12 * d / a
        assert h > 0 and (a - d / h) / 2 >= b
    # Ternary exception.
    for p0 in (162, 270, 324):
        p = Q(p0, 512)
        B = Q(7) if p0 < 324 else Q(32, 3)
        f = Q(1299, 100) if p0 < 324 else Q(141, 10)
        assert (1 - p) * B + 2 * p * (f - B) / 3 > Q(16, 3)
    assert Q(86, 100) * (Q(1299, 100) - Q(32, 3)) > Q(19, 10)
    assert Q(86, 100) * (Q(1299, 100) - 7) > Q(13, 4)
    assert Q(86, 100) ** 2 < Q(3, 4)


def roots_checks():
    # Moments of E8 roots, coordinates doubled, by orbit of each monomial.
    roots = []
    for i, j in combinations(range(8), 2):
        for u, v in product((-2, 2), repeat=2):
            r = [0] * 8
            r[i], r[j] = u, v
            roots.append(tuple(r))
    roots.extend(r for r in product((-1, 1), repeat=8) if r.count(-1) % 2 == 0)
    assert len(roots) == 240
    for j, scale in [(1, 60), (2, 36), (3, 30)]:

        def parts(n, b):
            if not n:
                yield ()
            for a in range(1, min(n, b) + 1):
                for rest in parts(n - a, a):
                    yield (a,) + rest

        for ns in parts(2 * j, 2 * j):
            raw = sum(prod(x**n for x, n in zip(r, ns)) for r in roots)
            coeff = Q(raw * factorial(2 * j), 4**j * prod(factorial(n) for n in ns))
            rhs = (
                0
                if any(n % 2 for n in ns)
                else scale * factorial(j) // prod(factorial(n // 2) for n in ns)
            )
            assert coeff == rhs
        print("root moment degree", 2 * j, "coefficient", scale)

    # Root classes modulo 2 E8.
    def root_class(r):
        return tuple(sum(x * y for x, y in zip(r, s)) // 4 % 2 for s in roots)

    counts = Counter(map(root_class, roots))
    assert len(counts) == 120 and set(counts.values()) == {2}
    h = Q(367, 25)
    assert 768 * Q(3, 157) < h
    assert 2 * h < 30 * Q(3, 2) - Q(15, 4) * Q(3, 2) ** 2
    assert 3 * (Q(1, 3) - Q(1, 16)) > Q(3, 5)
    assert 180 - Q(288**2, 4 * 150) > 41
    assert 41 * Q(36, 100) > h
    assert 180 - 576 * Q(36, 100) + 450 * Q(36, 100) ** 2 > 0
    assert Q(1, 8) * (180 - Q(288, 8) + Q(150, 64)) > h
    for x, y in ((Q(1), Q(27, 100)), (Q(3, 4), Q(2, 9)), (Q(2, 3), Q(18, 100))):
        assert (x * h) ** 2 < 3000 * y**2
    # Uniform sign bias and the two final event counts.
    w = Q(120, 256) * Q(15, 32)
    assert 8 * (w * Q(2, 3) - Q(1, 16)) > Q(3, 5)
    assert Q(16, 25) - Q(1, 13) > Q(5, 9)
    assert min(Q((16 * k) // 25, k) for k in (7, 9, 11)) >= Q(5, 9)
    assert w * (2 * Q(6, 7) + 6 * Q(5, 9)) - Q(8, 16) > Q(3, 5)


if __name__ == "__main__":
    price_checks()
    combined()
    roots_checks()
    print("checks passed")
