"""Second calculation of the mark costs. Adapted from the earlier conditional cap integrator."""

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


def calc(j0, stages):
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
    both = [0] * 4
    other = 0
    c = F(3, 2)
    for j, (a, k) in enumerate(stages, j0):
        assert 0 < a < 1000 and k > 0 and N * a % 1000 == 0
        for h in range(H * j // 200, H * (j + 1) // 200):
            price += 2 * g[h + 1][0] * single(a) // (k + 1)
            w = g[h][1]
            for i, s in enumerate((2, 1, 0, -1)):
                b = isqrt(h * h * S * S * (4 - s) // ((4 + s) * (H * H - h * h)))
                if s == 2:
                    other += 1 + w * loss(a, cosine(c, F(5, 2), s, True), b) // (k + 1)
                z = equal(a, cosine(c, c, s, False))
                d0 = loss(a, cosine(c, c, s, True), b)
                both[i] += 1 + w * (z + 2 * k * d0) // (k * (k + 1))

    # Project onto the first row. The threshold on the second axis increases.
    assert j0 * H % 200 == 0
    start = j0 * H // 200
    for i in range(start, H):
        cutoff = isqrt((8 * start + 3 * i) ** 2 * S**2 // (55 * (H * H - i * i)))
        if cutoff >= S:
            break
        t = F(cutoff, S)
        integral = sum((-1) ** k * comb(6, k) * t ** (2 * k + 1) / (2 * k + 1) for k in range(7))
        price -= 1 + int(g[i][1] * S * S * (F(1, 2) - F(3003, 2048) * integral) / 2)
    assert price > 0
    return [1 + H * S**3 // (2 * price)] + [1 + 10**9 * x // price for x in both + [other]]


if __name__ == "__main__":
    assert __debug__
    seen = set()
    for v, l, u in json.loads(Path(__file__).with_name("marks.json").read_text()):
        seen.add(v)
        assert l >= 87 and len(u) == 185 - l
        assert all(type(a) == type(k) == int for a, k in u)
        out = calc(l, u)
        cert = {
            60: [4080, 7880000, 710000, 90500, 3400, 10],
            120: [8700, 3750000, 234000, 29600, 1130, 10],
            47: [3120, 10000000, 1060000, 139000, 5300, 10],
            88: [6170, 5350000, 380000, 48000, 1800, 10],
        }
        print(v, l, *out, flush=True)
        assert all(x <= y for x, y in zip(out, cert[v], strict=True))

    assert seen == set(cert)
