"""Independent interpolation, spherical integration and Bernstein signs."""

from pathlib import Path
from fractions import Fraction as R
from functools import cache
from math import isqrt
import sys, json

home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parent / "average"))
from projections_cross import gram, terms, eval2, tensor, interpolate, sign, N

limits = [
    315,
    320,
    325,
    328,
    330,
    332,
    333,
    334,
    335,
    336,
    337,
    338,
    339,
    340,
    341,
    342,
    343,
    344,
    346,
    348,
    350,
    352,
    354,
    356,
    358,
    360,
    362,
    364,
    366,
    368,
    372,
    375,
    380,
    385,
    390,
]
prices = list(
    map(
        R,
        "0.75 2.5 7.5 13.5 18.5 25.5 29.5 34 39 44.5 50.5 57.5 65 73 82 92 102.5 114 141 172 208 253 303 360 425 500 580 670 700 700 700 700 700 700".split(),
    )
)
c = R("1.93")


def short(row, a, b):
    m, L = gram(row)
    assert N * m > 8 and (N * m - 8) ** 2 > N * 700 * L
    sign(interpolate(lambda s: 4 - eval2(row, s / 2, 4 - s * s / 4), 6), a, b, True)
    assert row[0] < 0 and 2 * b < c - 1

    def val(s, z, d):
        return sum(
            t * z**i * (s * z - 2 * d) ** j * (16 - s * s) ** (3 - j // 2)
            for t, (i, j) in zip(row, terms)
        )

    sign(interpolate(lambda s: -val(s, 0, 1), 6), a, b, True)
    tensor(lambda x, y: val(a * (1 - x) + b * x, 2 - 4 * y, 2), 6, 6)
    print("Near opposite", a, b)


def longer(row, l, h, cost):
    assert h <= R("1.70") and 4 * h < (1 + c) ** 2

    @cache
    def get(s):
        return gram([q * s**i * (16 - s * s) ** (j // 2) for q, (i, j) in zip(row, terms)])

    for mult in [0, 2]:

        def pay(s):
            return N * get(s)[0] - mult * eval2(row, s * s / 2, (8 - s * s / 2) ** 2)

        for f, d in [(pay, 12), (lambda s: pay(s) ** 2 - N * cost * get(s)[1], 24)]:
            p = interpolate(f, d)
            assert not any(p[1::2])
            sign(p[::2], l, h, True)
    for i in [-1, 0, 1, 2]:
        for j in [-1, 0, 1, 2]:
            if (i + j) ** 2 <= 4 * h:
                assert eval2(row, i + j, (i - j) ** 2) < 0
        if i < 0:
            continue
        sq = h * (16 - h) * (16 - i * i) / 64
        dist = R(1 + isqrt((sq.numerator * 10**18) // sq.denominator), 10**9)
        assert dist**2 > sq
        center = -i * (1 - h / 8)
        low, high = center - dist, min(-c, center + dist)
        if low <= high:
            sign(interpolate(lambda t: -eval2(row, i + t, (i - t) ** 2), 6), low, high, True)
    print("Sum parameters", l, h, "cost", cost)


def verify():
    assert sorted(prices) == prices and prices[-1] == 700 and N == 4010
    data = json.loads((home / "projections.json").read_text())
    assert len(data) == len(prices) + 2 == len(limits) + 1
    rows = [[R(v, 10**10) for v in row] for row in data]
    assert all(len(q) == 16 for q in rows) and R(".45") ** 2 > 8 - R(limits[-1], 50)
    short(rows[0], R(0), R(".25"))
    short(rows[1], R(".25"), R(".45"))
    for i, cost in enumerate(prices):
        longer(rows[i + 2], 8 - R(limits[i + 1], 50), 8 - R(limits[i], 50), cost)


if __name__ == "__main__":
    verify()
