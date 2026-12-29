"""Exact one-variable checks and a 288-point construction. Standard library only.

Run with assertions enabled. All arguments to verify are polynomials of
degree <= 12 on a half-line after the indicated denominator clearing.
Recover their coefficients by finite differences.
"""

from fractions import Fraction as F
from itertools import combinations
from math import factorial

edges = [-F(51, 100), -F(1, 4), -F(1, 20), F(0), F(1, 2)]


def values(i, t):
    if i == 4:
        z = edges[i] + t
    else:
        z = (edges[i] + edges[i + 1] * t) / (1 + t)
    x = max(z, -F(1, 4))
    b = x * x / (1 + x)
    q, p = 3 * x + b, x - 5 * b
    u = ((1 + 4 * x) / (4 + 4 * x)) ** 2
    w = max(F(0), (1 + x) * (1 - 2 * x) * (6 * x + 5) / (8 * x + 5))
    v = max(F(0), -F(1, 20) - x) / 4 + 3 * (x - z) / 4
    a = z - w * x
    B = w * b
    m = 1 - 7 * z / 5 - w
    k = (2 * m - 7 * a) / 3 + 3 * B if i <= 2 else z**2 if i == 3 else F(0)
    D = w * (F(10, 7) * (q / 8 - v) ** 2 + p**2 / 16)
    R = (
        (15 - 9 * q) * w / 8
        - w**2 * (1 - u)
        - F(15, 16)
        + 3 * z
        + w * v * (-9 * q - (1 - u) * w)
        - D
    )
    L = (
        (2 * a**2 + 2 * a * B + 3 * B**2) / 80
        + F(41, 100) * (D - F(25, 2952) * m) ** 2
        + (k**2 / 4 + 4 * (w * v) ** 2) / 32
    )
    T = [F(9, 100), -11 * z / 200, -11 * z / 200, z / 40, z / 40][i]
    # Multipliers of R and T R - L, respectively.
    g = (1 + x) * (8 * x + 5) if i < 4 else F(1)
    h = (1 + t) if i < 4 else F(1)
    yield h**6 * g * R
    yield h**12 * g**2 * (T * R - L)
    # The next four require only the denominator 8x+5.
    k0 = h**4 * (8 * x + 5)
    yield k0 * (a + 5 * B)
    yield k0 * (5 * a + 9 * B)
    yield k0 * k
    # Sufficient for 3 B - 7 a/3 + 2 max(m,0)/3 <= k
    if i <= 2:
        yield k0 * m
    else:
        yield k0 * (k + 7 * a / 3 - 3 * B)
        yield k0 * (k + (7 * a - 2 * m) / 3 - 3 * B)
    # Additional uniform lower bound for stability.
    yield h**6 * g * (R - (z**2 if i < 4 else z) / 4)


def coefficients(row):
    # Newton forward interpolation at nonnegative integers.
    xs, c = [F(1)], [F(0)] * len(row)
    for j in range(len(row)):
        for k, v in enumerate(xs):
            c[k] += v * row[0] / factorial(j)
        row = [y - x for x, y in zip(row, row[1:])]
        xs = [x - j * y for x, y in zip([0] + xs, xs + [0])]
    return c


def scalar():
    for i in range(5):
        rows = list(zip(*(values(i, F(t)) for t in range(16))))
        for j, row in enumerate(rows):
            c = coefficients(row)
            assert all(y == 0 for y in c[13:]), (i, j, c)
            assert min(c) >= 0, (i, j, c)
            if j < 2:
                p = [k for k, x in enumerate(c) if x]
                print("case", i, ("R", "TR-L")[j], "nonzero powers", p[0], "to", p[-1])
                assert len(p) == p[-1] - p[0] + 1
    assert sum(F(8, 3) ** i / factorial(i) for i in range(7)) > F(25, 2)
    assert sum(F(1, factorial(i)) for i in range(5)) > F(38, 15)
    assert F(26, 100) + F(144, 50) + F(5, 2) * F(8, 3) + F(9, 10) < 11


def construction():
    lines = [tuple(4 * int(i == j) for j in range(16)) for i in range(16)]
    for q in (0, 12, 22, 27, 39, 41, 53, 58):

        def sign(x):
            bits = [(x >> j) & 1 for j in range(4)]
            val = sum(((q >> j) & 1) * a * b for j, (a, b) in enumerate(combinations(bits, 2)))
            return (-1) ** val

        for y in range(16):
            lines.append(tuple(sign(x) * (-1) ** ((x & y).bit_count()) for x in range(16)))
    assert len(lines) == 144
    for i, u in enumerate(lines):
        for j, v in enumerate(lines):
            dot = sum(a * b for a, b in zip(u, v))
            assert abs(dot) == (16 if i == j else 0 if i // 16 == j // 16 else 4)
    print("Nine bases checked. Original coordinates divided by sqrt(6) have moment", 288 * 16 // 6)


if __name__ == "__main__":
    scalar()
    construction()
    print("PASS")
