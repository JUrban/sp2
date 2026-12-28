"""Exact checks for fixed binary codes with nonintegral minimizing metrics.
No external packages.
"""

from functools import reduce
from itertools import combinations
from operator import xor
from collections import Counter


def span(C):
    H = {0}
    for c in C:
        if c not in H:
            H |= {x ^ c for x in H}
    return H


def large():
    perm = [0, 1, 9, 14, 13, 11, 7, 6, 15, 2, 12, 5, 10, 4, 3, 8]
    assert sorted(perm) == list(range(16))
    ones = 65535
    C0 = {
        x
        for x in range(65536)
        if x.bit_count() % 2 == 0 and reduce(xor, (j for j in range(16) if x >> j & 1), 0) == 0
    }
    C1 = {sum(1 << perm[j] for j in range(16) if x >> j & 1) for x in C0}
    assert span(C0) == C0 and span(C1) == C1
    assert len(C0) == len(C1) == 2048 and len(C0 & C1) == 128
    assert min(min(x.bit_count() for x in C if x) for C in [C0, C1]) == 4
    q = 31
    d = Counter((x ^ q).bit_count() for x in C0)
    print("Distance from the new integer word", sorted(d.items()))
    keep = {x for x in C0 if 4 <= (x ^ q).bit_count() <= 12}
    assert 0 in keep and span(keep) == C0 and len(keep) == 1976
    integer = keep | {q, q ^ ones}
    assert all({x ^ ones for x in C} == C for C in (C0, C1, integer))
    assert len(span(C0 | C1)) == 32768
    # Quotient by the ones word, choosing the representative with high bit zero.
    C = {x for x in integer if x < 32768} | {x + 32768 for x in C1 if x < 32768}
    assert 0 in C and len(C) == 2013 and len(span(C)) == 65536
    A = {x ^ y for x in C for y in C}
    assert all(x.bit_count() >= 4 and x.bit_count() <= 12 for x in A if 0 < x < 32768)
    L = {x + 32768 * s for x in C1 if x < 32768 for s in range(2)}
    assert len(L) == 2048 and span(L) == L and L <= A
    print("Occupied", len(C), "span", len(span(C)), "sumset", len(A), "packing subspace", len(L))


def small():
    points = [0, 266, 334, 342, 369, 435]
    w = [0, 0, 0, 0, 0, 15, 13, 0, 0, 11, 13, 0, 15, 8, 4, 7]
    P = [256 + 16 * j + w[j] for j in range(16)]
    assert reduce(xor, P) == 0 and len(span(P)) == 512
    d = [17] * 512
    for i in range(65536):
        s = reduce(xor, (f for j, f in enumerate(P) if i >> j & 1), 0)
        d[s] = min(d[s], i.bit_count())
    assert max(d) == 5
    assert [d[x ^ y] for x, y in combinations(points, 2)] == [5] * 5 + [4] * 10
    C = set(points) | set(range(512, 528))
    A = {x ^ y for x in C for y in C}
    assert len(span(C)) == 1024 and all({x ^ y for x in C} != C for y in C - {0})
    assert span(range(512, 528)) <= A and len(span(range(512, 528))) == 32
    print("Syndrome minima", sorted(Counter(d).items()))
    print("Occupied", len(C), "span", len(span(C)), "sumset", len(A), "packing subspace", 32)


def basis():
    # Coordinates (0,1), (2,3), ... in eight copies of a unit triangular lattice.
    def rot(x, j):
        return ((x << j) | (x >> (16 - j))) & 65535

    def weight(x):
        return sum(((x >> (2 * k)) & 3) != 0 for k in range(8))

    w = sum(1 << i for i in [0, 2, 3, 4, 6])
    C = [0] + [rot(w, j) for j in range(16)]
    assert len(span(C)) == 65536
    costs = Counter(weight(x ^ y) for x, y in combinations(C, 2))
    assert sum(costs.values()) == 136 and min(costs) == 4
    for j in [0, 1]:
        print(
            "Differences starting at shift",
            j,
            [weight(rot(w, j) ^ rot(w, j + i)) for i in range(1, 16)],
        )
    print("Occupied", len(C), "span", len(span(C)), "difference weights", sorted(costs.items()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    large()
    small()
    basis()
