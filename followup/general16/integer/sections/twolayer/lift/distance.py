"""Independent replay for every displacement through a given squared radius."""

from fractions import Fraction as Q
from functools import lru_cache, partial
from math import comb, isqrt
from itertools import combinations_with_replacement
from pathlib import Path
import sys


def orbits(cut):
    for parity in [0, 1]:
        for d in combinations_with_replacement(range(parity, 1 + isqrt(4 * cut), 2), 8):
            if sum(v * v for v in d) <= 4 * cut:
                yield d


@lru_cache(None)
def character(label, d):
    head, x = label.split()
    r, s = map(int, head[1:])
    n = 8 - r - s
    t = Q(x)
    assert head[0] in ("+", "-") and 0 <= r <= 8 and 0 <= s <= 8 and n >= 0 and 0 < t <= 1
    half = d[0] % 2
    if half and s:
        return Q(0)
    # Choose which coordinates of d see cosine +1 or -1. Extract r and s.
    # For half-integral shifts factor out the product of half-angle cosines.
    basis = [Q(1), Q(1)]
    for i in range(2, max(d) + 1):
        basis.append(2 * basis[-1] * (t if i % 2 == 0 else 1) - basis[-2])
    A = {(0, 0): Q(1)}
    for v in d:
        B = {}
        for (i, j), w in A.items():
            B[i, j] = B.get((i, j), 0) + basis[v] * w
            if i < r:
                B[i + 1, j] = B.get((i + 1, j), 0) + w
            if j < s:
                B[i, j + 1] = B.get((i, j + 1), 0) + (-1) ** (v // 2) * w
        A = B
    z = A[r, s] / (comb(8, r) * comb(8 - r, s))
    if half:
        v = t**n
        a = Q(isqrt(v.numerator), isqrt(v.denominator))
        assert a * a == v
        z *= a if head[0] == "+" else -a
    return z


def tests(support, cut):
    for a, b in combinations_with_replacement(orbits(cut), 2):
        if sum(v * v for v in a + b) <= 4 * cut:
            yield (
                (a, b),
                [
                    (character(x, a) * character(y, b) + character(x, b) * character(y, a)) / 2
                    for x, y in support
                ],
            )


def replay(path, cut):
    support = []
    mass = []
    for s in Path(path).read_text().splitlines():
        if s and not s.startswith("#"):
            a, b, c, d, p = s.split()
            support.append((a + " " + b, c + " " + d))
            mass.append(int(p))
    assert min(mass) > 0 and support[0] == ("+80 1", "+80 1")
    D = sum(mass)
    assert 64 * mass[0] > D
    zero = count = 0
    for (a, b), row in tests(support, cut):
        count += 1
        z = sum(v * w for v, w in zip(row, mass))
        n = sum(v * v for v in a + b)
        if n == 0:
            assert z == D
        elif n < 16:
            assert z == 0
        else:
            assert z >= 0
        zero += z == 0
    print("frequencies", len(mass), "tests", count, "zeros", zero)
    print("ratio in 1e-10, rounded down", 64 * mass[0] * 10**10 // D)
    print("score ceiling in 1e-10, rounded up", -(-D * 10**10 // mass[0]))
    return Q(mass[0], D)


if __name__ == "__main__":
    assert __debug__
    for v in sys.argv[1:] or [12]:
        replay(f"ball{v}.txt", int(v))
