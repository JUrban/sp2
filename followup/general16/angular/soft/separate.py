"""Certify a chord inequality separating the trial measure. Rational arithmetic only."""

from math import comb
from fractions import Fraction as R
from pathlib import Path
from itertools import pairwise

c = [9999, 28041, 448732, 1525196, 1706856, 11358626, 0, 20910519]


def zonal(t, n, a):
    # Coefficients a of the normalized Gegenbauer polynomials.
    t = R(t)
    h, k = 1, t
    u = a[0] + a[1] * t
    for j in range(1, len(a) - 1):
        h, k = k, ((n - 2 + 2 * j) * t * k - j * h) / (n - 2 + j)
        u += a[j + 1] * k
    return u


def cost(s, d=c):
    return zonal(1 - R(s) / 8, 16, d) / d[0]


def bernstein(a, b, d):
    # Forward differences at i/7. Expand each falling factorial in the power basis.
    y = [cost(a + (b - a) * R(i, 7), d) for i in range(8)]
    p = [0] * 8
    q = [1]
    for j in range(8):
        for i, v in enumerate(q):
            p[i] += v * y[0]
        q = [R(7 * u - j * v, j + 1) for u, v in zip([0] + q, q + [0])]
        y = [v - u for u, v in pairwise(y)]
    assert sum(p) == cost(b, d) and p[0] == cost(a, d)
    return [sum(R(comb(i, j), comb(7, j)) * p[j] for j in range(i + 1)) for i in range(8)]


def cover(a, b, u, d=c):
    if max(bernstein(a, b, d)) < u:
        return 1
    assert b - a > R(1, 10**5)
    v = (a + b) / 2
    return cover(a, v, u, d) + cover(v, b, u, d)


if __name__ == "__main__":
    assert __debug__ and cost(0) < 3600
    z = [
        R(1829, 117045),
        R(1450, 8721),
        R(80962, 130815),
        R(30082, 23409),
        R(3976, 2907),
        R(32, 57),
    ]
    for i in range(6):
        x = R(i, 6)
        assert zonal(x, 15, z) == (x - R(1, 4)) * (x * x + R(10, 9) * x + R(31, 153)) ** 2
    assert sum(z) / z[0] == R(7965, 31) < 257
    print("Spherical caps at most 256. Q(4) negative, zonal value at one", cost(0))
    ch = [4, R(16, 3), R("6.001"), R("7.9789"), 8, 9, R("10.5605"), 11, 12, R("13.1384"), 16]
    h = [0, R(3, 20), 0, R(1, 50), R(1, 4), 0, 4, 18, 23, 0]
    for (a, b), u, m in zip(pairwise(ch), h, [0, 256, 0, 256, 30, 0, 3, 2, 1, 0]):
        n = cover(a, b, u)
        assert m * u < 39
        print(a, b, "strict bound", u, "intervals", n)
    for s in [R(4), R(16, 3)] + [
        R(line.split()[0])
        for line in Path(__file__).with_name("profile.txt").read_text().splitlines()[1:]
    ]:
        if s <= 16:
            assert cost(s) < 0
    assert R(4320 * (4320 - 3600), 39) > 79753
    print("All profile chords have strictly negative Q.")
