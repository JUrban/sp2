"""Full ordered calculation, including the end prices, for every integer U."""

from pathlib import Path
import sys, json
from fractions import Fraction as F
from itertools import product, permutations

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cross_binary import positive, zonal, polynomials, unit


def angular(x):
    if x >= -2:
        return 0
    z = F(x, 2)
    v = (z**2 - 4) * (z**2 - 1) * (20 - 11 * z - 4 * z * z) / 80
    f = F([16731, 0, -92319, -258290, -390345][-3 - x], 10**6)
    _, e, d = polynomials(x)
    return unit * 100 * (f + e / 720 + 91 * d / 2160000 - F(3843, 25000000) * v)


def check(row, done):
    low, high, branch, mode, rank = row["range"]
    assert mode == 4 and branch in (0, 1)
    assert (
        (rank == 8 and high <= 1068)
        or (rank == 10 and high <= 2305)
        or (rank == 12 and high <= 3048)
        or rank == 16
    )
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
    assert len(h) == 3 and min(h) >= 0 and sum(h) <= unit * 7571 // 10000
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
        v = (
            angular(x)
            + price(x)
            - r[0]
            + sum(c * zonal(16, j, F(x, 8)) for j, c in enumerate(r[1:], 1))
        )
        v += gram(x, x, 8) + 2 * ms[0][0][i + 1] - (sum(t) if x == -3 else 0)
        return v, b[i]

    pairs = [diag(x) for x in side]
    intercept = unit * 14200 + sum(c * p[0] for c, p in zip(t, data)) * rank
    linear = (
        unit * (F("40.4") + F("82.3") + F("12.5") + F(".015372") * 1710 - 300 - F(819, 430))
        + sum(r[1:])
        + ms[0][0][0]
        - price(-8)
    )
    H = F(125, 128) * max(0, F(3900, 4) - F(135 * high, 256)) ** 2 if branch else 0
    best = 10**9
    for u in range(low, high + 1):
        for v, z in pairs:
            assert v < (u - 2) * z
        rate = F(-intercept + h[1] * H - u * (linear + (u - 1) * r[0])) / (u * unit)
        assert rate > F(1, 10), (low, high, u, float(rate))
        best = min(best, rate)
        done.add((branch, u))
        if not H and branch:
            done.add((0, u))
    return count, best


if __name__ == "__main__":
    assert __debug__
    rows = json.loads(Path(__file__).with_name("kernels.json").read_text())
    done = set()
    out = [check(row, done) for row in rows]
    assert done == set(product((0, 1), range(76, 4321)))
    print("All", sum(n for n, v in out), "ordered triples passed")
    print("Worst rate above", int(min(v for n, v in out) * 10000), "/10000")
