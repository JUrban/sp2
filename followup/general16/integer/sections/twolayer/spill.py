"""A local excess at a vacancy. All coordinates doubled."""

from itertools import combinations
from collections import Counter


def unit(i, sign=1):
    return tuple(2 * sign * (i == j) for j in range(8))


def words():
    for mask in range(16):
        yield tuple((-1) ** ((j & mask).bit_count() ^ (mask >> 3)) for j in range(8))


def outer(block):
    # one shifted linear Hadamard family per axis coordinate
    for i in range(8):
        for s in (-1, 1):
            axis = unit(i, s)
            for w in words():
                v = tuple(-t if j == i else t for j, t in enumerate(w))
                if block == 0 and sum(v) < -2:
                    continue
                if s == 1 and i == 0 and v[0] == 1:
                    continue
                yield axis + v if block == 0 else v + axis


P = [unit(0) + unit(0), (0,) * 8 + (-1,) * 8]
for k in range(2):
    Q = list(outer(k))
    print("outer", k, len(Q))
    P.extend(Q)


def norm(x):
    return sum(t * t for t in x) // 4


def dist(x, y):
    return norm([a - b for a, b in zip(x, y)])


print("size", len(P), "shells", sorted(Counter(map(norm, P)).items()))
print("pairs", sorted(Counter(dist(x, y) for x, y in combinations(P, 2)).items()))
assert all((all((t - v[0]) % 2 == 0 for t in v) for x in P for v in (x[:8], x[8:])))
assert all(dist(x, y) >= 4 for x, y in combinations(P, 2))
print("score", sum({1: 116, 2: 16, 3: 1}[norm(x)] for x in P))
