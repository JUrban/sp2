"""Projection verification by interpolation and Gram--Schmidt. Standard library only."""

import json, sys
from fractions import Fraction as R
from functools import cache
from math import comb, isqrt, prod
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "six"))
from cross import solve, bern, sign, plus, scale, lin, invert

terms = [(k - j, j) for k in range(7) for j in range(0, k + 1, 2)]
tab = json.loads((here / "projections.json").read_text())
assert len(tab) == 14 and all(len(row) == 16 for row in tab)
data = [list(R(v, 10**10) for v in row) for row in tab]
star = invert(16, scale(R(".75"), lin([0, -1, 1, -2, 2, -R("2.83")])), 4)
assert min(star) > 0 and star[0] == 1
N = 4010


def expectation(j, k):
    # Recurrence for moments of two coordinates on twice the unit sphere.
    if (j | k) & 1:
        return R(0)
    if j:
        return R(4 * (j - 1), 14 + j + k) * expectation(j - 2, k)
    if k:
        return R(4 * (k - 1), 14 + k) * expectation(0, k - 2)
    return R(1)


def orthogonal():
    G = [[expectation(i + j, l + k) for j, k in terms] for i, l in terms]
    basis = []
    for i, (_, _) in enumerate(terms):
        col = [R(int(i == j)) for j in range(len(G))]
        for v, gv, norm in basis:
            col = [x - y * gv[i] / norm for x, y in zip(col, v)]
        z = [sum(u * v for u, v in zip(row, col)) for row in G]
        assert all(not w for w in z[:i])
        assert z[i] > 0 and col[i] == 1
        basis.append((col, z, z[i]))
    return basis


orth = orthogonal()


def gram(c):
    A = R(0)
    for (i, j), (_, v, norm) in zip(terms, orth):
        t = i + j
        a = sum(u * v0 for u, v0 in zip(c, v))
        if t == 0:
            mu = a
        else:
            h = comb(t + 14, 14) + comb(t + 13, 14)
            A += h * a * a / norm / star[t]
    return mu, A


def vec(x, y):
    # y is the square of the second coordinate.
    return [x**i * y ** (j // 2) for i, j in terms]


def eval2(c, x, y):
    return sum(a * b for a, b in zip(c, vec(x, y)))


@cache
def transform(n):
    nodes = [R(i, n) for i in range(n + 1)]
    return [
        bern(solve([[x**j for j in range(n + 1)] + [R(int(x == u))] for x in nodes]), R(0), R(1))
        for u in nodes
    ]


def tensor(fun, n, m):
    def apply(row):
        return [sum(x * y for x, y in zip(row, col)) for col in zip(*transform(len(row) - 1))]

    a = [apply([fun(R(i, n), R(j, m)) for j in range(m + 1)]) for i in range(n + 1)]
    c = [apply(row) for row in zip(*a)]
    return cut(c)


def cut(c, d=0):
    if max(map(max, c)) < 0:
        return 1
    assert d < 60 and max(c[0][0], c[0][-1], c[-1][0], c[-1][-1]) < 0
    left = []
    right = []
    for row in zip(*c):
        n = len(row)
        left.append([sum(comb(i, j) * row[j] for j in range(i + 1)) / 2**i for i in range(n)])
        right.append(
            [sum(comb(i, j) * row[-1 - j] for j in range(i + 1)) / 2**i for i in reversed(range(n))]
        )
    return cut(left, d + 1) + cut(right, d + 1)


def interpolate(fun, n):
    return solve([[R(i) ** j for j in range(n + 1)] + [fun(R(i))] for i in range(n + 1)])


def short(c, a, b):
    mu, L = gram(c)
    assert mu * N > 8 and (N * mu - 8) ** 2 > N * 420 * L
    sign(interpolate(lambda s: 4 - eval2(c, s / 2, 4 - s * s / 4), 6), a, b, True)
    assert c[0] < 0

    def test(s, t, h):
        return sum(
            v * t**i * (s * t - 2 * h) ** j * (16 - s * s) ** (3 - j // 2)
            for v, (i, j) in zip(c, terms)
        )

    count = 0
    for h in (1, 2):
        count += tensor(lambda x, y: test(a * (1 - x) + b * x, 2 * h * y - 2, h), 6, 6)
    if a >= R(1, 2):

        def neg(x, y):
            s = a + (b - a) * x
            t = -1 - (2 * s - 1) * y
            return sum(
                v * t ** (i + j) * s ** (6 - i) * (16 - s * s) ** (3 - j // 2)
                for v, (i, j) in zip(c, terms)
            )

        count += tensor(neg, 12, 6)
        sign(
            interpolate(
                lambda s: (
                    -sum(
                        v * s ** (6 - i) * (16 - s * s) ** (3 - j // 2)
                        for v, (i, j) in zip(c, terms)
                    )
                ),
                12,
            ),
            a,
            b,
            True,
        )
    else:
        assert b <= R(".5")
    print("Short projection", a, b, "checked on", count, "subinterval products")


def larger(c, l, h, H):
    def ext(s):
        return R(1 + isqrt((s.numerator * 10**18) // s.denominator), 10**9)

    for i in range(3):
        for j in range(3):
            if (i + j) ** 2 <= 4 * h:
                assert eval2(c, i + j, (i - j) ** 2) < 0
        # The two endpoints are monotone in r. Round the square root outwards.
        center = -i * (1 - h / 8)
        width = ext(h * (1 - h / 16) * (4 - R(i * i, 4)))
        low, high = center - width, min(R(-1), center + width)
        if low <= high:
            sign(interpolate(lambda z: -eval2(c, i + z, (i - z) ** 2), 6), low, high, True)
    if h >= 1:
        m = 2 * (ext(h) - 1)
        tensor(lambda t, z: eval2(c, -2 - m * t, (z * m * t) ** 2), 6, 6)
    sign(interpolate(lambda r: -eval2(c, r / 2, (8 - r / 2) ** 2), 6), l, h, True)

    @cache
    def get(s):
        return gram([q * s**i * (16 - s * s) ** (j // 2) for q, (i, j) in zip(c, terms)])

    mu = interpolate(lambda s: get(s)[0], 6)
    bound = interpolate(lambda s: N * get(s)[0] ** 2 - H * get(s)[1], 12)
    for p in (mu, bound):
        assert not any(p[1::2])
        sign(p[::2], l, h, True)
    print("Raw projection", l, h, "above", H)


if __name__ == "__main__":
    for c, l, h in zip(data, ["0", ".25", ".5"], [".25", ".5", ".64"]):
        short(c, R(l), R(h))
    r = list(map(R, "1.48 1.4 1.36 1.30 1.2 1.06 1 .90 .80 .75 .6 .4".split()))
    H = list(map(R, ".66 2.4 4 7 15 37 62 100 156 195 275".split()))
    assert R(".64") ** 2 > r[-1]
    for c, l, h, z in zip(data[3:], r[1:], r, H):
        larger(c, l, h, z)
