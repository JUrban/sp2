"""Independent exact checks of root moments and endpoint comparisons."""

from fractions import Fraction as Q
from math import factorial, isqrt, prod
from itertools import permutations, product, combinations_with_replacement
from collections import Counter


def roots():
    R = set()
    for a, b in product([-2, 2], repeat=2):
        R.update(permutations((a, b) + (0,) * 6))
    R.update(x for x in product([-1, 1], repeat=8) if sum(x) % 4 == 0)
    return list(R)


def check(R):
    assert len(R) == 240
    total = 0
    for p, s in enumerate([120, 30, 18, 15]):
        for term in combinations_with_replacement(range(8), 2 * p):
            e = Counter(term)
            t = sum(prod(x[i] for i in term) for x in R)
            if any(j % 2 for j in e.values()):
                assert t == 0
            else:
                u = prod(factorial(i) for i in e.values())
                v = prod(factorial(i // 2) for i in e.values())
                assert factorial(2 * p) * t * v == 2 * 4**p * u * s * factorial(p)
            total += 1
    print("Moment coefficients", total)
    for r in R:
        p = Counter(abs(sum(x * y for x, y in zip(r, z))) for z in R)
        assert p == {0: 126, 4: 112, 8: 2}
    print("Odd directions 112 at all", len(R), "roots")


def det():
    F = Q("14.48")
    K = 2**16
    assert (256 / F) ** 2 < 313
    assert 79 * F**2 > 256**2 * (Q(1, 2) + Q(1, K)) ** 2
    assert Q(256, 283) * (1 + Q(15, K)) < Q(".905")
    assert Q(".9046") * (1 + Q(800, K**2)) < Q(".905")
    first = []
    last = []
    for d in range(1, 79):
        if d % 4 not in (0, 1):
            continue
        n = 1 + isqrt(255 // d)
        if F**2 * d * n * n > 256**2:
            continue
        first.append(d)
        n = {8: 8, 12: 6, 17: 5}.get(d, 4 if 29 <= d <= 40 else 3 if d >= 65 else n)
        if F**2 * d * n * n <= 256**2:
            last.append(d)
    print("Before improvements", *first)
    print("After improvements", *last)
    assert last == [1, 4, 16, 64]


if __name__ == "__main__":
    check(roots())
    det()
