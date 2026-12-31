"""Multiplicities for the transfer, using doubled integer coordinates."""

from itertools import product, combinations
from collections import Counter

zero = (0,) * 8
axis = [tuple(s * (i == j) for j in range(8)) for i in range(8) for s in (2, -2)]
C = [
    tuple(x + y for x, y in zip(a, b))
    for a, b in combinations(axis, 2)
    if a != tuple(-u for u in b)
]
H = list(product((1, -1), repeat=8))
A = [v for v in H if v.count(-1) % 2 == 0]
W = [v for v in H if v.count(-1) % 2 == 1]
assert (len(A), len(axis), len(C), len(W)) == (128, 16, 112, 128)
assert 512 + 16 * (2 * len(A) + len(axis) ** 2 + 2 * len(C)) + 2 * len(W) * len(axis) == 32 * 512


def line(x, y):
    # The word block is listed first. Identify a vector with its negative.
    z = x + y
    return z if z[0] > 0 else tuple(-v for v in z)


def diff(u, v):
    return tuple(a - b for a, b in zip(u, v))


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


a = Counter(line(diff(u, v), b) for u in A for v in axis if dot(u, v) == -2 for b in axis)
b = Counter(line(diff(u, w), v) for u in C for w in W if dot(u, w) == 0 for v in axis)
assert a.keys() == b.keys()
assert set(a.values()) == {2} and set(b.values()) == {14}
assert all(dot(z, z) == 20 for z in a)
print("per orientation", len(a), "lines, multiplicities", min(a.values()), min(b.values()))
