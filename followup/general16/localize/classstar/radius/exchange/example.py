"""The value 102 at one root of the reciprocal grid. Doubled coordinates."""

from itertools import product, combinations
from functools import reduce
from operator import xor

if not __debug__:
    raise RuntimeError("Enable assertions")


def grid(v):
    assert sum(v) % 4 == 0
    assert any(
        all((v[i] - v[0] - (i & h).bit_count()) % 2 == 0 for i in range(16)) for h in range(16)
    )


def convert(v):
    w = [x for a, b in zip(v[::2], v[1::2]) for x in (a + b, a - b)]
    assert not any(x % 2 for x in w)
    p = tuple(x // 2 for x in w)
    grid(p)
    assert sum(z * z for z in p) == 12
    return p


S = [
    {1, 2, 4, 8, 15},
    {1, 3, 5, 9, 14},
    {2, 3, 6, 10, 13},
    {4, 5, 6, 11, 12},
    {7, 8, 9, 10, 12},
    {7, 11, 13, 14, 15},
]
assert all(len(a & b) == 1 for a, b in combinations(S, 2))
assert all(reduce(xor, t, 0) == 0 for t in S)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def norm(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b))


B = [[3] + [-1] * 15] + [[3] + [-1 if j in t else 1 for j in range(1, 16)] for t in S]
W = []
for t in S:
    sites = []
    for signs in product([-2, 2], repeat=5):
        if signs.count(2) % 2:
            continue
        v = [2] + [0] * 15
        for i, s in zip(sorted(t), signs):
            v[i] = s
        if max(dot(v, b) for b in B) <= 8:
            sites.append(v)
    print("support", sorted(t), "survivors", len(sites))
    assert len(sites) == 10
    W.extend(sites)
b = list(map(convert, B))
w = list(map(convert, W))
assert all(norm(u, v) >= 16 for u, v in combinations(b + w, 2))
assert all(u[0] + u[1] == 3 for u in b)
assert all(u[0] + u[1] == 2 for u in w)
n = sum(norm(u, v) == 20 for u, v in combinations(b, 2))
print("sizes", len(b), len(w), "charge", 6 * len(b) + len(w), "pairs at five", n)
assert (len(b), len(w), n) == (7, 60, 6)
