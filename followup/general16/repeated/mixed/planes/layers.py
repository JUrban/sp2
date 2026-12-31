"""Verify the root path estimates for arbitrary odd layers in U/sqrt(2)."""

from fractions import Fraction as Q
from itertools import combinations
from math import ceil

weights = (1, 2, 3, 4, 6, 5, 4, 3, 2)
edges = [(0, 8), (8, 7), (7, 6), (6, 5), (5, 4), (4, 3), (3, 1), (4, 2)]


def inner(v, w):
    return sum(a * b for a, b in zip(v, w))


def setup():
    basis = [[0] * i + [2] + [0] * (7 - i) for i in range(8)]

    def add(a, b, m=1):
        return [x + m * y for x, y in zip(a, b)]

    a = [
        add([-x for x in basis[-1]], basis[-2], -1),
        [1, -1, -1, -1, -1, -1, -1, 1],
        add(basis[0], basis[1]),
    ]
    for i in range(6):
        a.append(add(basis[i + 1], basis[i], -1))
    assert len(a) == 9 and all(inner(v, v) == 8 for v in a)
    assert all(sum(x * m for x, m in zip(t, weights)) == 0 for t in zip(*a))
    for i, j in combinations(range(9), 2):
        hit = (i, j) in edges or (j, i) in edges
        assert inner(a[i], a[j]) == -4 * hit
    # determinant of simple root Gram in undoubled coordinates.
    g = [[Q(inner(x, y), 4) for x in a[1:]] for y in a[1:]]
    d = 1
    for i in range(8):
        d *= g[i][i]
        for j in range(i + 1, 8):
            f = g[j][i] / g[i][i]
            g[j] = add(g[j], g[i], -f)
    assert d == 1


def longest(i, rest):
    return 1 + max(
        [0] + [longest(j, rest - {j}) for j in rest if (i, j) in edges or (j, i) in edges]
    )


def paths():
    rows = []
    for mask in range(1, 512):
        Z = {i for i in range(9) if not mask >> i & 1}
        cost = sum(w for j, w in enumerate(weights) if j not in Z)
        size = 1 + max([0] + [longest(i, Z - {i}) for i in Z])
        if size < 7 and cost <= 3:
            assert Z == {0, 1, 2, 3, 4, 5, 6, 8}
            # 1,3,4,5,6 with branch 2 gives E6.
            size = 7
        rows.append((cost, size))
    for p in range(3, 32, 2):
        E = min(k for c, k in rows if c <= p)
        D = ceil(Q(32, p + 1))
        k = min(D, E)
        bound = (Q(256, k) + Q(19, 4)) / p
        if p == 3:
            assert bound < Q(69, 5)
        elif p == 5:
            assert bound < Q(56, 5)
        else:
            assert bound < Q(101, 10)
        print(p, D, E, ceil(bound * 1000))


def columns():
    T = 16 - Q(1, 256)
    assert T - Q(3, 32) > Q(159, 10)
    assert T - Q(3, 32) - 1 > Q(149, 10)
    assert Q(17, 2) + Q(16, 3) < Q(149, 10)
    # Subspace bounds when three columns are large.
    assert Q(3, 64) + Q(1, 32) <= Q(3, 32)
    assert Q(3, 64) + Q(1, 64) + Q(1, 32) == Q(3, 32)
    assert Q(3, 64) + Q(3, 128) < Q(3, 32)
    # Very large column, nonempty complementary row.
    assert Q(3, 64) + Q(1, 32) < Q(3, 32)
    lo = Q(149, 10)
    assert lo - Q(56, 5) > Q(9, 2) * Q(4, 5)
    assert lo - Q(101, 10) > Q(9, 2)
    assert 5 * (lo - Q(17, 2)) + Q(17, 2) > Q(65, 2)
    assert Q(3, 128) + Q(1, 16) < Q(3, 32)
    r = Q(2, 3)
    assert lo - Q(69, 5) > Q(3, 2) * r
    lo = T - Q(3, 64) - r / 4
    assert lo - Q(69, 5) > Q(5, 2) * r
    assert 3 * (lo - Q(9, 2) * r) > Q(65, 2)
    assert Q(4, 3 * 128) + r / 8 == Q(3, 32)
    print("binary span and column checks passed")


if __name__ == "__main__":
    setup()
    print("index, D and E bounds on reciprocal, layer upper in .001")
    paths()
    columns()
