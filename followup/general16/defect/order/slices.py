"""Independent bounds by conditioning on the first coordinate in each pair of caps."""

from fractions import Fraction as F
from functools import cache
from math import isqrt, comb
from pathlib import Path
import json

S = 10**14
N = 5000  # first cap coordinate
T = 60000  # second cap coordinate after conditioning
H = 2400  # height on the sphere


# Use 333/106 < pi < 355/113.
def floor_root(a):
    return isqrt(a.numerator * S**2 // a.denominator)


def densities():
    # Coordinates on unit spheres in dimensions 14, 15, 16.
    a = 0
    tails = [0] * (T + 1)
    for i in reversed(range(T)):
        u = T * T - i * i
        a += u**5 * (1 + isqrt(u * S * S))
        tails[i] = 1 + a * 4096 * 106 // (924 * 333 * T**12)
    d15 = [1 + 3003 * S * (N * N - i * i) ** 6 // (2048 * N**13) for i in range(N)]

    def f(i):
        u = H * H - i * i
        lo = u**6 * isqrt(u * S * S)
        return lo * 16384 * 113 // (3432 * 355 * H**13), 1 + (lo + u**6) * 16384 * 106 // (
            3432 * 333 * H**13
        )

    return tails, d15, [f(i) for i in range(H + 1)]


@cache
def cosine(t, u, s, compete):
    if compete:
        # Project y,z off x, xy=-t, yz=-u, xz=s.
        z = t * s - 4 * u
        d = (16 - t * t) * (16 - s * s)
    else:
        z = 4 * s - t * u
        d = (16 - t * t) * (16 - u * u)
    r = floor_root(F(z * z, d))
    return r + 1 if z >= 0 else -r


def calc(stages, m=24):
    p, d, g = densities()

    @cache
    def equal(a, r):
        # Integrate twice over the part with smaller first coordinate.
        x = (S - r) * T * T
        y = S + r
        assert x > 0 and y > 0
        total = 0
        for i in range(N * a // 1000, N):
            j = isqrt(i * i * x // ((N * N - i * i) * y))
            if j >= T:
                break
            total += d[i] * p[j]
        return 2 * total

    def loss(a, r, b):
        # Threshold for second coordinate increases with first.
        assert r < 0 and b >= 0
        t = N * b
        w = S * S - r * r
        assert w > 0
        res = 0
        for i in range(N * a // 1000, N):
            j = isqrt(((t - r * i) * T) ** 2 // ((N * N - i * i) * w))
            if j >= T:
                break
            res += d[i] * p[j]
        return res

    @cache
    def single(a):
        # 3003/2048 times an even polynomial in the coordinate.
        x = F(a, 1000)
        z = sum((-1) ** i * comb(6, i) * x ** (2 * i + 1) / (2 * i + 1) for i in range(7))
        return int(S * S * (F(1, 2) - F(3003, 2048) * z))

    price = 0
    both = [0] * (m + 3)
    one = [0] * 3
    c = F(9, 5)
    v = [c + (2 - c) * i / m for i in range(m + 1)]
    parts = [(2, v[i], v[i + 1]) for i in range(m)] + [(s, c, 2) for s in (1, 0, -1)]
    for j, (a, k) in enumerate(stages, 10):
        assert 0 < a < 1000 and k > 0 and N * a % 1000 == 0
        for h in range(H * j // 200, H * (j + 1) // 200):
            price += g[h + 1][0] * single(a) // (k + 1)
            w = g[h][1]
            b = [isqrt(h * h * S * S * (4 - s) // ((4 + s) * (H * H - h * h))) for s in range(3)]
            for s in range(3):
                r = cosine(2 if s else c, 2, s, True)
                one[2 - s] += 1 + w * loss(a, r, b[s]) // (2 * (k + 1))
            for i, (s, l, u) in enumerate(parts):
                z = equal(a, cosine(c, l, s, False))
                if s == 2:
                    left = loss(a, cosine(l, l, 2, True), b[2])
                    right = loss(a, cosine(u, c, 2, True), b[2])
                else:
                    # Bound both orders individually, increasing s to zero as needed.
                    r = cosine(2, c, 1, True) if s == 1 else cosine(c, c, 0, True)
                    left = right = loss(a, r, b[max(0, s)])
                both[i] += 1 + w * (z + k * (left + right)) // (2 * k * (k + 1))
    v = [max(both[:m]), *both[m:], *one]
    return [1 + H * S**3 // (2 * price)] + [1 + 10**10 * x // price for x in v]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rows = json.loads(Path(__file__).with_name("scores.json").read_text())
    assert H % 200 == 0
    assert len(rows) == 2 and all(
        len(row) == 175 and all(type(a) == type(k) == int for a, k in row) for row in rows
    )
    for i, bounds in enumerate(
        [
            (3200, 56900000, 1000000, 20000, 100, 5300000, 300, 10),
            (4400, 39000000, 680000, 34000, 100, 3200000, 30, 10),
        ]
    ):
        v = calc(rows[i])
        print("Conditional bounds", i, *v, flush=True)
        assert all(x <= y for x, y in zip(v, bounds, strict=True))
    print("Both cap tests passed by conditional integration")
