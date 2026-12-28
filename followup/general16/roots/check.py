"""Arithmetic checks for roots.tex. Python standard library only."""

from fractions import Fraction as F
from itertools import combinations, product
from random import Random


def roots(n):
    # Work in one factor. All coordinate vectors are doubled.
    R = []
    for i, j in combinations(range(n), 2):
        for a, b in product((-2, 2), repeat=2):
            z = [0] * n
            z[i], z[j] = a, b
            R.append(tuple(z))
    if n == 8:
        R.extend(z for z in product((-1, 1), repeat=8) if sum(z) % 4 == 0)
    return R


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def root_check(n):
    R = roots(n)
    S = set(R)
    assert len(R) == len(S) == n * 30
    assert all(dot(x, x) == 8 for x in R)
    for i, j in product(range(n), repeat=2):
        assert sum(r[i] * r[j] for r in R) == 240 * (i == j)
    for r in R:
        neighbors = [s for s in R if dot(r, s) == 4]
        assert len(neighbors) == 56
        assert all(sub(r, s) in S for s in neighbors)
        assert tuple(map(sum, zip(*neighbors))) == tuple(28 * x for x in r)
        proj = [tuple(2 * y - x for x, y in zip(r, s)) for s in neighbors]
        # Check the perpendicular moment before division by three.
        for i, j in product(range(n), repeat=2):
            actual = sum(s[i] * s[j] for s in proj)
            diag = 8 * (i == j) - r[i] * r[j]
            expected = 24 * diag if n == 8 else 8 * diag + 48 * (1 if i == j else -1) * r[i] * r[j]
            assert actual == expected
    print(n, len(R), "roots, moments and projection sums verified")


def phases(n):
    # Dotting a doubled root with an integer vector modulo four gives
    # a group character with values in {1,i,-1,-i}.
    R = roots(n)
    rng = Random(n + 127)
    for _ in range(24):
        v = [rng.randrange(4) for _ in range(n)]
        f = [(1, 1j, -1, -1j)[dot(v, r) % 4] - 1 for r in R]
        w = [sum(x * y for x, y in zip(f, col)) for col in zip(*R)]
        norm = lambda x: int(x.real) ** 2 + int(x.imag) ** 2
        # The projection is (r.w)/240. Scale through by 240.
        loss = sum(norm(240 * x - dot(r, w)) for r, x in zip(R, f))
        assert loss * 7 <= 8 * 240**2 * sum(norm(x) ** 2 for x in f)
    print(n, "residual inequality tested on 24 characters")


def constants():
    assert F(1, 4) + F(56, 60) ** 2 < F(8, 7)
    assert 480 * 18 * 2 == 17280 and (112 + 4) // 4 == 29
    assert 36 * (480 + 16 * 480) == 293760
    assert F(31 * 8, 7) < 36
    assert 2 * (F(17, 15) * 36 + 2) <= 86
    assert 2 * F(17, 15) * F(15, 2) <= 18
    assert 2 * F(17, 15) * 4320 <= 9792
    for prod, K, den in [(False, 1218, 400000), (True, 17000000, 6000000000)]:
        q = 42 * 29
        r = 42 * 17280
        if prod:
            q = 18 + 86 * (32 + 484 * 14 * 29)
            r = 9792 + 86 * (293760 + 484 * 14 * 17280)
            assert q == 16902114 and r == 10094951232
        assert q <= K and r <= 600 * K
        d = F(5, den)
        a = 4 * d - 2 * d * d
        assert 32 * d * K <= F(1, 2)
        assert a * K <= F(1, 16)
        assert 600 * d * d / a <= 151 * d
        assert 1 / (225 * a * K) >= F(1, 15)
        assert F(32 * 2, 225) * (216 + 151) <= 105
        assert 105 * d < 1
        print("Energy coefficients", q, r, "and contraction ratio", 32 * d * K)
    print("All checks passed")


if __name__ == "__main__":
    assert __debug__
    for n in (16, 8):
        root_check(n)
        phases(n)
    constants()
