"""The twenty omissions and the four-deletion counterexample in corners.tex."""

from itertools import product, combinations as choose
from collections import Counter
from fractions import Fraction as Q


def times_t(u):
    # Multiplication on pairs of bits modulo t^2+t+1, component by component.
    def step(v):
        return (v << 1) ^ (7 if v & 2 else 0)

    return step(u & 3) | (step(u >> 2) << 2)


def main():
    blocks = {frozenset((i, j, k, i ^ j ^ k)) for i, j, k in choose(range(16), 3)}
    assert len(blocks) == 140
    directions = {frozenset((0, a, times_t(a), a ^ times_t(a))) for a in range(1, 16)}
    omitted = {frozenset(x ^ h for x in line) for line in directions for h in range(16)}
    assert len(directions) == 5 and len(omitted) == 20 and omitted <= blocks
    assert Counter(frozenset(p) for line in omitted for p in choose(line, 2)) == Counter(
        frozenset(p) for p in choose(range(16), 2)
    )
    print(
        "twenty omissions with all pairs covered once",
        16 * len(blocks - omitted),
        "signed vectors kept",
    )

    z = [2, 2] + [0] * 6 + [1] * 8  # doubled coordinates
    assert sum(x * x for x in z) == 16
    offending = []
    at_limit = 0
    for B in blocks:
        for s in product([-1, 1], repeat=4):
            q = sum(a * z[j] for j, a in zip(sorted(B), s))
            if q > 4:
                offending.append((B, s))
            if q == 4:
                at_limit += 1
    assert len(offending) == 4
    assert all(
        s == (1, 1, 1, 1) and {0, 1} <= B and len([j for j in B if j >= 8]) == 2
        for B, s in offending
    )
    assert max(map(abs, z)) == 2
    print("incompatible signings", len(offending), "compatible at distance two", at_limit)

    # Rank 9 argument and the error constants.
    assert 140 - 7 * 35 + 21 * 7 - 35 == 7
    assert 7 - 9 * (8 // 3) // 4 >= 3
    assert Q(11, 6) * Q(3, 50) == Q(11, 100)
    assert (2 - 2 * Q(11, 100)) ** 2 > 3
    assert (2 + Q(1, 400)) ** 2 < 4 + Q(3, 200)
    assert 18 * Q(1, 400) + Q(3, 200) == Q(3, 50)
    print("rank and error constants pass")


if __name__ == "__main__":
    assert __debug__
    main()
