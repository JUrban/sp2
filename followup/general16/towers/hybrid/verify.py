"""Exact integer checks for a mixed Hamming and Euclidean auxiliary function.

Run with assertions enabled in this directory. No numerical packages.
"""

from fractions import Fraction as Q
from math import comb, factorial, prod, isqrt
from pathlib import Path
import sys


def arctan(q, m):
    return sum(Q((-1) ** i, (2 * i + 1) * q ** (2 * i + 1)) for i in range(m))


DEN = 10**15
PI = 3141592653589793
# Machin identity via tan subtraction with the angle in (0,pi/2).
assert 16 * arctan(5, 16) - 4 * arctan(239, 5) > Q(PI, DEN)


def kraw(n, k, j):
    return sum((-1) ** i * comb(j, i) * comb(n - j, k - i) for i in range(k + 1))


def systems(d, c):
    n = 16 - d
    for k, line in enumerate(c):
        yield [-v for v in line], max(4 - k, 0)
    for j in range(n + 1):
        yield (
            [
                (-1) ** i * sum(kraw(n, k, j) * row[i] for k, row in enumerate(c))
                for i in range(len(c[0]))
            ],
            0,
        )


def laguerre(d, coef):
    # Multiply all polynomials by the same number 2^D D! to clear denominators.
    D = len(coef) - 1
    return [
        (-1) ** j
        * sum(
            a
            * comb(i, j)
            * (factorial(D) // factorial(i))
            * 2 ** (D + j - i)
            * prod(2 * m + d - 2 for m in range(j + 1, i + 1))
            for i, a in enumerate(coef)
            if i >= j
        )
        for j in range(D + 1)
    ]


def initial(p, r):
    # x = (PI*r + D*DEN*t)/DEN, t=z/(1-z).
    # Multiply by (1-z)^D DEN^D D!, in the Bernstein basis.
    D = len(p) - 1
    return [
        sum(
            a * comb(i, j) * (PI * r) ** (i - j) * DEN ** (D - i) for i, a in enumerate(p) if i >= j
        )
        * (DEN * D) ** j
        * factorial(j)
        * factorial(D - j)
        for j in range(D + 1)
    ]


def check(c, l=0):
    if min(c) > 0:
        return 1, l
    assert l < 80 and c[0] > 0 and c[-1] > 0, l
    left = []
    right = []
    while c:
        left.append(c[0] << (len(c) - 1))
        right.append(c[-1] << (len(c) - 1))
        c = [x + y for x, y in zip(c, c[1:])]
    s, a = check(left, l + 1)
    t, b = check(right[::-1], l + 1)
    return s + t, max(a, b)


def load(path):
    lines = Path(path).read_text().splitlines()
    d = int(lines[0])
    c = [[int(x) for x in line.split()] for line in lines[1:]]
    assert 1 <= d <= 16 and 1 <= len(c) <= 17 - d
    assert len({len(v) for v in c}) == 1
    assert 1 <= len(c[0]) - 1
    return d, c


def verify(path):
    d, c = load(path)
    print("Dimension", d, "continuous,", 16 - d, "binary. Rows", len(c), "degree", len(c[0]) - 1)
    central = []
    sizes = []
    for i, (lag, r) in enumerate(systems(d, c)):
        p = laguerre(d, lag)
        central.append(p[0])
        sizes.append(check(initial(p, r)))
    print(
        "All",
        len(sizes),
        "signs pass with",
        sum(x for x, _ in sizes),
        "intervals and depth",
        max(y for _, y in sizes),
    )
    a, b = -central[0], central[len(c)]
    assert a > 0 and b > 0
    v = Q((32 * a) ** 2, 2**d * b**2)
    fac = 10**14
    bound = isqrt(v.numerator * fac**2 // v.denominator) + 1
    assert Q(bound, fac) ** 2 > v
    print("Squared ratio", v)
    print(f"Ratio below {bound // fac}.{bound % fac:014d}")
    return v


if __name__ == "__main__":
    assert __debug__
    for f in sys.argv[1:] or sorted(Path(".").glob("d?.txt")) + ["plane.txt"]:
        verify(f)
