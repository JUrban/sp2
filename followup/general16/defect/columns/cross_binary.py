"""Cross-check using doubled signed products, explicit ultraspherical coefficients and principal determinants."""

from pathlib import Path
from math import factorial as fact, prod
from fractions import Fraction as F
from itertools import product, permutations
from functools import cache
import json


@cache
def zonal(d, l, u, v=1):
    # homogeneous polynomial evaluated at product u, squared radii product v
    def a(i):
        return F(
            (-1) ** i * prod(d - 2 + 2 * j for j in range(l - i)), 2**i * fact(i) * fact(l - 2 * i)
        )

    den = F(prod(d - 2 + j for j in range(l)), fact(l))
    return sum(a(i) * u ** (l - 2 * i) * v**i for i in range(l // 2 + 1)) / den


def check_aux():
    for R in [1, 2, 4, 8]:
        for x in [0, 1, 2, 4]:
            z2, z4, z6 = [zonal(16, i, F(x, 4)) for i in (2, 4, 6)]
            for same in [True, False] if x in (0, 2) else [x == 4]:
                w = (-1) ** x
                p = 5168 * z6
                p += (R * same + w) * (77520 * z6 + 1395 * z2) + (R * same - w) * (
                    2925 * z2 + 44880 * z4
                )
                assert p + 682 == ((682 * 240 + 220 * (R - 1) * 576) if x == 4 else 0)

    def f(t):
        return F(3, 4) * t * (t - 4) * (t - 1)

    bs = []
    for a in (4, 2):
        c = [F(0)] * 4
        for k in range(3, -1, -1):
            # Recover coefficients in descending degree by finite differences.
            coeff = [
                (-1) ** j * fact(2 * k) // (fact(j) * fact(2 * k - j)) for j in range(2 * k + 1)
            ]
            c[k] = sum(
                m * (f((a * j) ** 2) - sum(c[i] * zonal(16, 2 * i, F(j)) for i in range(k + 1, 4)))
                for j, m in enumerate(coeff)
            ) / sum(m * zonal(16, 2 * k, F(j)) for j, m in enumerate(coeff))
        bs.append(c)
    b, c = bs
    assert b[0] == 1 and min(b) > 0 and c[0] == F(1, 4)
    assert sum(c[j] ** 2 / b[j] for j in range(1, 4)) < F(128, 125)
    for i in range(5):
        assert f(F(i * i, 4)) <= F(135, 256) * (i % 2)
    print("Both auxiliary tests passed")


def positive(matrix):
    n = len(matrix)
    assert all(len(row) == n and all(type(t) == int for t in row) for row in matrix)
    assert all(matrix[i][j] == matrix[j][i] for i in range(n) for j in range(i))
    current = matrix
    det = 1
    while current:
        top = current[0][0]
        assert top > 0
        out = []
        for row in current[1:]:
            a = []
            for x, y in zip(row[1:], current[0][1:]):
                q, r = divmod(top * x - row[0] * y, det)
                assert r == 0
                a.append(q)
            out.append(a)
        det, current = top, out


@cache
def polynomials(x):
    y = F(x, 2)
    v = prod(y - i for i in range(-2, 3))
    return (3 * v * (100 * y + 283) / 400, 3 * v * y / 4, 3 * v * (y + 3) * (y + 40) / 172)


unit = 10**12


def check(row, done):
    low, high, branch, mode, rank = row["range"]
    assert mode == 3 and branch in (0, 1)
    assert (rank == 8 and high <= 1088) or (rank == 10 and high <= 2575) or rank == 16
    ms = row["M"]
    t = row["theta"]
    assert len(t) == 4 and min(t) >= 0
    side = [4, 2, 0, -2, -3, -4, -5, -6]
    if branch:
        side.append(-7)
    for j, m in enumerate(ms):
        assert len(m) == len(side) + (1 if j == 0 else 0)
        positive(m)
    h, r, b = row["h"], row["a"], row["balance"]
    assert len(h) == 3 and min(h) >= 0 and sum(h) > 0
    assert len(r) == 8 and min(r) >= 0
    assert len(b) == len(side)
    assert all(type(u) == int for u in t + h + r + b)

    def price(x):
        return sum(f * g for f, g in zip(h, polynomials(x)))

    def gram(x, y, z):
        i, j = side.index(x), side.index(y)
        return sum(
            m[i + (l == 0)][j + (l == 0)]
            * zonal(15, l, F(8 * z - x * y, 40), F((64 - x * x) * (64 - y * y), 1600))
            for l, m in enumerate(ms)
        )

    data = [
        (4080, 7880000, 710000, 90500, 3400),
        (8700, 3750000, 234000, 29600, 1130),
        (3120, 10000000, 1060000, 139000, 5300),
        (6170, 5350000, 380000, 48000, 1800),
    ]

    def corner(x, y, z):
        w = gram(x, y, z) + b[side.index(x)]
        if x == y == -3:
            j = 1 if z == 4 else 2 if z == 2 else 3 if z == 0 else 4
            w += F(sum(c * p[j] for c, p in zip(t, data)), 10**9)
        elif x == -3 and y in (-7, -5):
            w += F(2 * sum(t), 10**8)
        return w

    count = 0
    for x, y, z in product(side, repeat=3):
        if 256 + x * y * z < 4 * (x * x + y * y + z * z):
            continue
        count += 1
        assert sum(corner(*p) for p in permutations((x, y, z))) < 0

    def diag(x):
        i = side.index(x)
        v = price(x) - r[0] + sum(c * zonal(16, j, F(x, 8)) for j, c in enumerate(r[1:], 1))
        v += gram(x, x, 8) + 2 * ms[0][0][i + 1] - (sum(t) if x == -3 else 0)
        return v, b[i]

    pairs = [diag(x) for x in side]
    intercept = sum(c * p[0] for c, p in zip(t, data)) * rank
    linear = sum(r[1:]) + ms[0][0][0] - price(-8)
    H = F(125, 128) * max(0, F(4170, 4) - F(135 * high, 256)) ** 2 if branch else 0
    best = 10**9
    for u in range(low, high + 1):
        for v, z in pairs:
            assert v < (u - 2) * z
        rate = F(-intercept + h[1] * H - u * (linear + (u - 1) * r[0])) / (u * sum(h))
        assert rate > 150, (low, high, u, float(rate))
        best = min(best, rate)
        done.add((branch, u))
        if not H and branch:
            done.add((0, u))
    return count, best


if __name__ == "__main__":
    assert __debug__
    check_aux()
    rows = json.loads(Path(__file__).with_name("projections.json").read_text())
    done = set()
    out = [check(row, done) for row in rows]
    assert done == set(product((0, 1), range(1, 4321)))
    print("All", sum(n for n, v in out), "ordered triples passed")
    print("Worst rate above", int(min(v for n, v in out) * 10000), "/10000")
