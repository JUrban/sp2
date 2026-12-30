"""Polar covering calculation. Coordinates here are doubled."""

from itertools import combinations, product
from operator import xor
from functools import reduce


def parity(B):
    return sum(B) % 2, reduce(xor, (i for i, x in enumerate(B) if x), 0)


def vectors():
    for i in range(16):
        for s in (-4, 4):
            yield [s * (j == i) for j in range(16)]
    for B in combinations(range(16), 4):
        if not reduce(xor, B):
            for v in product((-2, 2), repeat=4):
                x = [0] * 16
                for i, t in zip(B, v):
                    x[i] = t
                yield x
    for v in product((0, 1), repeat=16):
        if parity(v) == (0, 0):
            yield [1 - 2 * t for t in v]


def frame(A, v):
    assert sum(a * a for a in v) == 24
    Y = [[2 * t - c for t, c in zip(x, v)] for x in A if sum(a * b for a, b in zip(x, v)) == 12]
    assert len(Y) == 72
    for i in range(16):
        for j in range(16):
            assert sum(y[i] * y[j] for y in Y) == 192 * (i == j) - 8 * v[i] * v[j]
    assert all([-t for t in y] in Y for y in Y)
    print("72 neighbors, antipodal after projection, second moment 12")


def types():
    totals = {}
    for v in product((0, 1), repeat=16):
        if sum(v) == 6 and parity(v) == (0, 0):
            I = [i for i, x in enumerate(v) if x]
            assert len({reduce(xor, T, 0) for r in [1, 3, 5] for T in combinations(I[:5], r)}) == 16
            totals["integer"] = totals.get("integer", 0) + 64
    totals["half"] = 16 * 2048
    assert sum(totals.values()) == 61440
    print("Squared length six", totals)


if __name__ == "__main__":
    assert __debug__
    A = list(vectors())
    assert len(A) == 4320
    types()
    frame(A, [-3] + [1] * 15)
    frame(A, [2 * int(i in {0, 1, 2, 4, 8, 15}) for i in range(16)])
