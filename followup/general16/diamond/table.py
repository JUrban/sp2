"""Produce a continuous majorant for the common-neighbor inequality, with exact rationals."""

from fractions import Fraction as Q
from math import comb, ceil
from pathlib import Path
import json
import sys

E = Q(9, 2000)
SCALE = 100000
B = [
    Q(t, 100)
    for t in (27, 29, 31, 33, 35, 37, 39, 41, 43, 45, 47, 50, 53, 56, 60, 65, 70, 80, 90, 100)
]
COEF = [Q(v, 1000) for v in (1000, 0, 18844, 38306, 32065, 152835)]
assert sum(COEF) == Q(24305, 100)


def polynomial():
    a, b = [Q(1)], [Q(0), Q(1)]
    f = [Q(1)] + [Q(0)] * 5
    for j in range(1, 5):
        c = [Q(0)] + [(2 * j + 13) * t / (j + 13) for t in b]
        for i, z in enumerate(a):
            c[i] -= j * z / (j + 13)
        for i, z in enumerate(c):
            f[i] += COEF[j + 1] * z
        a, b = b, c
    assert sum(f) == sum(COEF)
    return f


F = polynomial()


def upper(a, b):
    # Bernstein coefficients on [a,b]
    assert -1 <= a <= b < 1
    v = [
        sum(F[r] * comb(r, j) * a ** (r - j) for r in range(j, 6)) * (b - a) ** j / comb(5, j)
        for j in range(6)
    ]
    return max(sum(comb(i, j) * v[j] for j in range(i + 1)) for i in range(6))


def cap(d):
    # d is the lower endpoint of a bin of width 1/1000.
    D = d / 2 - 1
    if D > 2 * E + 4 * E**2:
        return min(15, ceil(1 / (D - 2 * E)) - 2)
    assert d < Q(202, 100)
    z = 1 / (4 - d) if d <= 2 else d / 4
    c = 1 - (1 - 5 * E**2) / (2 * (1 + E - z))
    ratios = [(2 * b / 14 - c * (Q(1, 14) + b * b)) / ((1 - c) * (1 + b) ** 2) for b in B]
    b = B[ratios.index(max(ratios))]
    assert max(ratios) > 0 and 2 * b >= c and b * b - 2 * b * c + Q(3, 16) >= 0
    return (1 / max(ratios)) // 1


def build():
    def value(j):
        a, b = Q(j, 1000), Q(j + 1, 1000)
        t = upper(1 - 2 * b / (3 - E), 1 - 2 * (a - E**2) / (3 + 4 * E))
        return 0 if t <= 0 else ceil(SCALE * t * cap(a))

    v = [value(j) for j in range(1000, 2510)]
    assert upper(Q(-1), 1 - 2 * (Q(251, 100) - E**2) / (3 + 4 * E)) <= 0
    assert v[-1] == v[0] == 0
    return [max(a, b) for a, b in zip([0] + v, v + [0])]


if __name__ == "__main__":
    v = build()
    print("Knots", len(v), "peak", Q(max(v), SCALE), "nonzero", sum(t > 0 for t in v))
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(json.dumps(v) + "\n")
