"""Determinant comparison in integer.tex. No floating point arithmetic."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import isqrt

GOAL = Q(1023, 1024)
STEPS = (Q(1, 2), 1, 2, 4)


def check(g, m, n):
    # g is the reduced exponent, 0 or 1. m is the rounded reciprocal.
    maximum = 0
    count = 0
    for r in range(9):

        def bound(j, r=r):
            if j > r:
                return 0
            ceiling = (m - 1) // (2**j) + 1
            return Q(256, 2 ** (g + j)) * min(Q(3, 4) ** (r - j), Q(1, ceiling))

        for u, v in combinations_with_replacement(STEPS, 2):
            D = Q(3 + g, 8) / u + Q(r, 4) / v
            F = bound(0)
            if u < 4:
                F = min(F, max(4 * u, bound(1) + 2 * u))
            if v < 4:
                F = min(F, max(4 * v, bound(2) + 2 * (u + v)))
            count += 1
            if F + D > maximum:
                maximum = F + D
                arg = (r, u, v)
    assert count == 90
    assert maximum**2 < 256 * n * GOAL**2
    print(g, m, n, maximum, *arg)
    return maximum**2 / (256 * n)


def main():
    ratios = []
    print("g m least_n maximum r u v")
    for g in (0, 1):
        first = {}
        for n in range(2, 258):
            if n % 4 not in ((1,) if g == 0 else (1, 2, 3)):
                continue
            # m is the least positive integer with m^2 4^g n >= 256.
            m = 1 + isqrt(255 // (4**g * n))
            assert (m - 1) ** 2 * 4**g * n < 256 <= m**2 * 4**g * n
            first.setdefault(m, n)
        assert 1 in first  # every later n also gives m=1
        for m, n in first.items():
            ratios.append(check(g, m, n))
    assert len(ratios) == 13
    print("1170 bounds. Largest squared ratio", max(ratios), "<", GOAL**2)


if __name__ == "__main__":
    main()
