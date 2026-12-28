"""Arithmetic checks for holes.tex. Standard Python, no floating point."""

from fractions import Fraction as F
from random import Random
from itertools import combinations


def sqrt_upper(a):
    # Small rational upper bound sufficient for these constants.
    from math import isqrt

    return F(isqrt(a * 10**12) + 1, 10**6) if a else F(0)


def constants():
    U = F(1, 50)
    d = 2 * U
    a = 2 * d - d * d / 2
    assert a == F(99, 1250)
    assert d * d / 4 + a / 2 == d and (4 - d) * d == 2 * a
    assert 480 * 30 // 16 == 900
    assert 30 * 480 * 2 // 16 == 1800
    assert F(240, 1800) / a - F(7, 12) > 1
    assert (F(1, 8) - d) / (1800 * a) > F(1, 1700)
    loss = 512 * (96 * a * U + 192 * U**2) / (1800 * a)
    assert loss < F(33, 40)
    for delta in [F(0), F(1, 4)]:
        assert 1 + delta / 2 - F(33, 40) / (1 - delta) >= F(1, 40)
    assert 1 - 8 * sqrt_upper(2) * U > F(77, 100)
    assert F(2, 77) - F(1, 160) > 8 * U**2 + 480 * 31 // 2 * d**2 / 1700
    print("Loss coefficient", loss, "< 33/40")
    count = 0
    for r in range(33):
        k = 32 - r
        for b in range(k % 2, min(k, 3 * r) + 1, 2):
            for j in range(max(b - r, 0), b + 1):
                if r == 1 and (b, j) not in [(1, 0), (3, 3)]:
                    continue
                count += 1
                s = sqrt_upper(2 * b - 2 * j)
                f = sqrt_upper(2) * (r * k + 2 * b) + s * k + 2 * sqrt_upper(6) * j
                assert f <= 96 * r
                if k < 16:
                    assert 4 * k + F(k * k, 8) <= 172 * r
                else:
                    assert 2 * r * (k + 1) <= 64 * r
                    assert F(32 * r, k) <= 2 * r
                    assert 4 * sqrt_upper(2 * k * r) + 2 * r <= 34 * r
                    assert 24 * j <= 72 * r
    assert 64 + 2 + 34 + 72 + 16 <= 192
    print(count, "parameter triples in the numerical relaxation checked")


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def center(A):
    m = [F(sum(col), len(A)) for col in zip(*A)]
    return [sub(row, m) for row in A]


def algebra():
    # Test the local expansion on inputs with no root or sign assumptions.
    random = Random(31121)
    for k in (1, 2, 5, 9, 16, 19, 24, 29, 30, 31, 32):
        A, B = [[[random.randrange(-5, 6) for _ in range(16)] for _ in range(k)] for _ in range(2)]
        hits = [dot(sub(A[i], A[j]), sub(B[i], B[j])) for i, j in combinations(range(k), 2)]
        M = [sum(col) for col in zip(*A)]
        N = [sum(col) for col in zip(*B)]
        assert sum(hits) == k * sum(map(dot, A, B)) - dot(M, N)
        C, D = center(A), center(B)
        diag = list(map(dot, C, D))
        H = [[dot(c, d) for d in D] for c in C]
        terms = sum(sum(x * x for x in row) for row in H)
        terms += sum(dot(row, col) for row, col in zip(H, zip(*H)))
        assert dot(hits, hits) == k * dot(diag, diag) + sum(diag) ** 2 + terms
    print("Centered sums over all pairs agree on eleven tests")


if __name__ == "__main__":
    assert __debug__
    constants()
    algebra()
