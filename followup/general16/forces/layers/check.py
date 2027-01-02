"""Exact checks for layers.tex. Use coordinates in units of sqrt(2)."""

from itertools import permutations, product
from fractions import Fraction as Q
from collections import defaultdict


def add(x, y, a=1):
    return tuple(i + a * j for i, j in zip(x, y))


def det(u, v, w):
    return sum(u[i] * (v[i - 2] * w[i - 1] - v[i - 1] * w[i - 2]) for i in range(3))


O = (0, 0, 0)
D = {
    (0, 1): (0, 1, 1),
    (0, 2): (1, -1, 0),
    (0, 3): (-1, 0, -1),
    (1, 2): (-1, 0, 1),
    (1, 3): (1, 1, 0),
    (2, 3): (0, -1, 1),
}
D.update({(j, i): add(O, v, -1) for (i, j), v in D.items()})
labels = range(4)
offsets = [O] + [D[0, i] for i in range(1, 4)]
basis = [
    add(add(offsets[i], D[i, j]), offsets[j], -1)
    for i in labels
    for j in labels
    if 0 < i < j
]
index = abs(det(*basis))
assert index == 32


def member(x):
    return all(det(x, b, c) % index == 0 for b, c in permutations(basis, 2))


def norm(v):
    return 2 * sum(a * a for a in v)


def neighbors(i):
    return {j: D[i, j] for j in labels if i != j}


def matrix(data):
    return [
        [2 * sum(v[i] * v[j] * p for v, p in data.items()) for j in range(3)]
        for i in range(3)
    ]


def walk(i, t):
    dist = {(i, O): Q(1)}
    for _ in range(t):
        new = defaultdict(Q)
        for (j, u), x in dist.items():
            new[j, u] += x / 2
            for k, v in neighbors(j).items():
                new[k, add(u, v)] += x / 6
        dist = new
    out = {u: x for (j, u), x in dist.items()}
    assert len(out) == len(dist) and sum(out.values()) == 1
    assert all(sum(x * v[k] for v, x in out.items()) == 0 for k in range(3))
    assert sum(x * norm(v) for v, x in out.items()) == 2 * t
    return out


def maxdet(d):
    # Return M_t / (2 sqrt(2)).
    return max(
        abs(det(u, v, w)) * d[u] * d[v] * d[w] for u, v, w in product(d, repeat=3)
    )


all_dirs = {v: Q(1, 12) for v in D.values()}
assert len(all_dirs) == 12
assert matrix(all_dirs) == [[Q(4, 3) * (i == j) for j in range(3)] for i in range(3)]
for i in labels:
    for j in labels:
        disp = add(offsets[j], offsets[i], -1)
        assert member(disp) == (i == j)
        for v in product(range(-1, 2), repeat=3):
            if norm(v) == 4:
                assert member(add(v, disp, -1)) == (D.get((i, j)) == v)
    assert all(sum(v[k] for v in neighbors(i).values()) == 0 for k in range(3))
    d, e = walk(i, 1), walk(i, 2)
    assert maxdet(d) == 0 and maxdet(e) > 0
    # intensity 4 / (32 * 2 sqrt(2)); a = 16 sqrt(2), constant.
    # (4.2) cubed for t=2 and k=3 is M_2 * a <= 32^3.
    assert 64 * maxdet(e) <= 32**3
    print(i, "M1 = 0, M2 / (2 sqrt(2)) =", maxdet(e))
print("index", index, "12 oriented edges, mean tensor (4/3) I, all checks passed")
