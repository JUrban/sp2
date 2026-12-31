"""Saturated determinant and two-column comparisons for an odd split plane."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from math import isqrt, ceil

T = 16 - Q(1, 256)


def lower(n):
    return Q(isqrt(n * 10**16), 10**8)


def upper(x):
    return Q(ceil(10**7 * x), 10**7)


@lru_cache(None)
def compare(a, k, special):
    # Units stretched by sqrt(n), a=2^(effective exponent).
    best = 0
    for t in range(9):

        def B(j):
            if j > t:
                return 0
            c = ceil(Q(k, 2**j)) + int(j == 0 and special)
            return Q(256, a * 2**j) * min(Q(3, 4) ** (t - j), Q(1, c))

        if a == 1 and t == 0:
            best = max(best, B(0))
            continue
        for u, v in combinations_with_replacement([Q(1, 2), 1, 2, 4], 2):
            R = Q(3 + (a > 1), 8) / u + Q(t, 4) / v
            A = B(0)
            if u < 4:
                A = min(A, max(4 * u, B(1) + 2 * u))
            if v < 4:
                A = min(A, max(4 * v, B(2) + 2 * (u + v)))
            best = max(best, A + R)
    return best


def cap(n):
    assert n > 1 and n % 4
    z = Q(51, 4)  # a>=32
    for g in range(5):
        a = 2**g
        D = n * a * a
        if D % 4 not in (0, 1):
            continue
        k = 1 + isqrt(255 // D)
        z = max(z, compare(a, k, D in [8, 17, 65] or 29 <= D <= 40))
    return max(10, upper(z / lower(n)))


def stage():
    assert 40 * (32 + 48) ** 2 < 32**2 * 255
    assert (256 + Q(19, 4)) ** 2 < 563 * 11**2
    for n in range(2, 563):
        if not n % 4:
            continue
        u = n // 2 if n % 2 == 0 else n
        B = cap(n)
        if B <= Q(23, 2):
            continue
        L = upper(1 / lower(2 * u) * 2)
        if B + 6 / (u * B) + L <= T:
            continue
        yield n, u, B


def finish(n, u, B):
    candidates = [(B + 8 / (u * B), 0)]
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        R = Q(p - 1, p) if p < 37 else 1
        L = upper(2 * R / lower(2 * u))
        C = Q(6, u * p)
        H = cap(n * p * p) if p < 37 else 10
        b = min(H, B - L)
        assert Q(23, 2) - L > 10 and H >= 10
        candidates.append((B + C / b + L**2 / (B - b), p))
    v, p = max(candidates)
    assert v < T
    print(n, u, ceil(10000 * B), ceil(10000 * v), p)


if __name__ == "__main__":
    assert Q(5215, 20) ** 2 < 10**2 * 37**2 * 2
    rows = list(stage())
    assert [n for n, u, B in rows] == [2, 5, 17, 65, 66, 257]
    print("n u upper and final (both units .0001), controlling p (0 first endpoint)")
    for r in rows:
        finish(*r)
    print("all below", T)
