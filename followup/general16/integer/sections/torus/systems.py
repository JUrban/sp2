"""Root systems in dimension at most eight. Exact calculations without imports from the search."""

from fractions import Fraction as Q
from math import prod
from collections import Counter


def ade():
    # Name, rank, determinant, maximum distance squared in dual classes, number of roots.
    for n in range(1, 9):
        yield f"A{n}", n, n + 1, Q((n + 1) ** 2 // 4, n + 1), n * (n + 1)
    for n in range(4, 9):
        yield f"D{n}", n, 4, Q(n, 4), 2 * n * (n - 1)
    yield "E6", 6, 3, Q(4, 3), 72
    yield "E7", 7, 2, Q(3, 2), 126
    yield "E8", 8, 1, Q(0), 240


def lists(allowed, rank):
    yield ()
    for i, x in enumerate(allowed):
        if x[1] <= rank:
            for tail in lists(allowed[i:], rank - x[1]):
                yield (x,) + tail


def a1():
    # A lower bound for pi in the volumes of unit balls.
    v = [Q(1), Q(2)]
    for n in range(2, 8):
        v.append(v[-2] * 2 * Q(314, 100) / n)
    for r in range(1, 8):
        n = 8 - r
        c2 = 2**r * (v[n] / (n + 2)) ** 2 * (2 - Q(r, 8)) ** (n + 2)
        print(r, "A1 lower squared", c2)
        assert 9 * c2 > 32**2 or (16 + 2 * r) ** 2 * c2 > 256**2


def systems():
    t = Counter()
    for seq in lists(list(ade()), 8):
        if all(x[0] == "A1" for x in seq):
            continue
        name = "".join(x[0] for x in seq)
        r = sum(x[1] for x in seq)
        n = 8 - r
        b = sum(x[3] for x in seq)
        f = sum(x[4] for x in seq)
        assert b < 4
        c2 = prod(x[2] for x in seq) * (4 - b) ** n * Q(3, 4) ** (n * (n - 1) // 2)
        excess = max(81 * c2 / 64**2, (16 + f) ** 2 * c2 / 256**2)
        assert excess >= 1
        if excess == 1:
            assert name in ["D4D4", "D8", "E8"]
            print("sharp", name, c2, f)
        t[r] += 1
    print("ADE counts by rank", sorted(t.items()), "total", sum(t.values()))


if __name__ == "__main__":
    systems()
    a1()
