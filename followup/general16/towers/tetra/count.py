"""Supplementary exact checks for the local accounting in tetra.tex.

The proof of the bound is analytic and uses the classical 3D kissing number.
Here we enumerate local incident counts without assuming that they glue to a
configuration. Values in the tables are three times the local contributions.
"""

from fractions import Fraction as Q
from math import comb
from itertools import product


def possible(n, c):
    options = []
    for b in range(7):
        for t in range(7 - b):
            for h in range((2 * (n - 2) - t) // 4 + 1):
                d = 6 - b - t
                e = 2 * (n - 2) - 4 * h - t
                if d == 0 and c:
                    if e < b or c > 8 or (c >= 5 and b > 0):
                        continue
                g = 3 * d + e
                assert g == b + 2 * (n - 5) - 4 * h + 4 * d
                options.append((b, t, h, d, g))

    # At an index the totals of t and h must be divisible by 2 and 3.
    # Retain gamma itself up to 36. Larger values cannot give a high score.
    states = {(0, 0, 0, False, 0)}
    for _ in range(n - 1):
        more = set()
        for B, T, H, s, G in states:
            for b, t, h, d, g in options:
                if B + b + c > 12 or G + g > 36:
                    continue
                sat = s or d == 0
                if sat and c >= 5 and B + b > (5, 2, 1, 0)[c - 5]:
                    continue
                more.add((B + b, (T + t) % 2, (H + h) % 3, sat, G + g))
        states = more
    for b, t, h, s, g in states:
        if t == 0 and h == 0:
            yield b, s, g


def check_rows(n):
    best = []
    for c in range(11):
        vals = []
        for b, s, g in possible(n, c):
            v = 3 * b + 6 * c - g
            vals.append(v)
            if n % 2:
                assert (g - b) % 4 == 0
                assert not c or g >= b
                if c == 0 and b == 12 and g == 0:
                    continue
                assert v <= 32 + 2 * c
                if s and not (c == 8 and g == 0):
                    assert v <= 36 + c
                    assert v < 36 + c or c in (0, 4, 8)
                if s and c <= 7:
                    assert v < 42 or (v == 42 and c == 7 and b == g == 0)
            else:
                assert g + b >= 2 * (n - 1)
                if n == 6:
                    assert v <= 30 + 2 * c
        best.append(max(vals, default="-"))
    print(n, "max 3v by c for gamma <=36", *best)


def arithmetic():
    # Bound areas and cosine of the sum of cap radii.
    assert Q(3, 4) < Q(20, 23) ** 2 and Q(5, 6) < Q(21, 23) ** 2
    assert Q(2, 3) < Q(9, 11) ** 2
    # sqrt(5/8) - 1/(2 sqrt(6)) > 1/sqrt(3)
    assert Q(790, 1000) ** 2 < Q(5, 8)
    assert Q(205, 1000) ** 2 > Q(1, 24)
    assert Q(585, 1000) ** 2 > Q(1, 3)
    assert Q(1) + Q(4, 9) + 4 - 2 * Q(1732, 1000) < 2 and Q(1732, 1000) ** 2 < 3
    # Vertex products on the tangent triangle. The three off-diagonal
    # products are 1/2, sqrt(3/8), sqrt(3/8).
    assert Q(3, 8) > Q(1, 2) ** 2

    # Check every possible nontrivial edge boundary in the four-cube.
    profiles = [1 << 30] * 17
    for v in range(1 << 16):
        bd = 0
        for bit in (1, 2, 4, 8):
            low = sum(1 << x for x in range(16) if x & bit == 0)
            bd += ((v ^ (v >> bit)) & low).bit_count()
        profiles[v.bit_count()] = min(profiles[v.bit_count()], bd)
    assert [i for i, z in enumerate(profiles) if z == 4] == [1, 15]
    assert min(profiles[1:16]) == 4
    print("minimum four-cube boundaries", *profiles)

    # In the exceptional triple argument only a cube matching exactly
    # one of the three signs can pair off that index inside the triple.
    counts = [sum(sum(signs) == k for signs in product([0, 1], repeat=3)) for k in range(4)]
    assert 2 * counts[2] + 4 * counts[3] > 8
    for n in range(5, 129):
        assert 4 * comb(n, 3) + 12 * comb(n, 2) + 12 * n + 10 + 2 * n == 2 * (n + 3) + 4 * comb(
            n + 3, 3
        )
        if n % 2:
            assert (4 * comb(n + 3, 3)) % 16 == 0
            assert 32 * n + 46 <= 3 * (12 * n + 9)
            assert 3 * (6 + 16) + 32 * (n - 1) < 3 * (12 * n + 8)
        elif n >= 10:
            assert 46 + 48 * n - 2 * n * (n - 1) < 3 * (12 * n + 9)
    for a, c in product(range(7), range(23)):
        if 3 * a + 2 * c >= 46 or a == 6 and c > 8 or a == 5 and c > 10:
            continue
        if 3 * a + c >= 27 and a % 2 == 1:
            assert a == 3 and c == 18
        assert 3 * a + c < 30
    print("cap, sign and parity inequalities pass")


if __name__ == "__main__":
    assert __debug__
    arithmetic()
    for n in (5, 6, 7, 8, 9, 13, 17):
        check_rows(n)
