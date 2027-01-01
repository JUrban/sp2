"""Verify the marked five-pair inequalities with the standard library only.

Run python3 -ISB certify.py. A coordinate here is twice a coordinate
in the integral model of the paper. Pair separation squared is 32.
"""

from itertools import combinations
from functools import reduce
from operator import xor
from collections import Counter
import json
from pathlib import Path
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions.")

bits = range(16)
zero = (0,) * 16
other = (5,) + (1,) * 15


def mask(s):
    return sum(1 << int(i) for i in s)


def unpack(b):
    return [int((b >> i) & 1) for i in bits]


H = [mask(i for i in bits if (i & a).bit_count() & 1) for a in bits]
F = H + [a ^ 65535 for a in H]
P = [H[i] & H[j] for i, j in combinations([1, 2, 4, 8], 2)]
Q = [reduce(xor, (v for j, v in enumerate(P) if i >> j & 1), 0) for i in range(64)]
table = {f ^ w: i for i, w in enumerate(Q) for f in F}
assert len(table) == 2048
for w in table:
    assert all((w & f).bit_count() % 2 == 0 for f in F)


def label(z):
    assert len(z) == 16
    s = z[0] & 1
    assert all(type(u) is int and u % 2 == s for u in z)
    w = [(u - s) // 2 for u in z]
    assert sum(w) % 2 == 0
    return s + 2 * ((sum(w) // 2) % 2) + 4 * table[mask(i for i, b in enumerate(w) if b & 1)]


def maps():
    basis = [[1] * 16, [4] + [0] * 15] + [[2 * i for i in unpack(p)] for p in P]
    assert list(map(label, basis)) == [1 << i for i in range(8)]

    def walsh(z):
        a = [sum((-1) ** ((i & j).bit_count() % 2) * x for i, x in enumerate(z)) for j in bits]
        assert all(v % 4 == 0 for v in a)
        return tuple(v // 4 for v in a)

    for act in (
        lambda z: tuple(z[(i >> 1) + 8 * (i & 1)] for i in bits),
        lambda z: tuple(z[i ^ (2 * (i & 1))] for i in bits),
        walsh,
    ):
        assert act(other) == other
        images = list(map(label, map(act, basis)))
        G = [reduce(xor, (a for j, a in enumerate(images) if (i >> j) & 1), 0) for i in range(256)]
        assert sorted(G) == list(range(256)) and G[3] == 3
        yield G
    yield [x ^ 3 for x in range(256)]


def d2(v, w):
    return sum((x - y) ** 2 for x, y in zip(v, w, strict=True))


def certificate(T, windows):
    assert 1 <= len(windows) <= 10
    labels = sorted([0, 3, *T] * 2)
    assert len(set(labels)) == 5 and len(labels) == 10
    assert all(type(t) is int and 0 <= t < 256 for t in labels)
    choices = []
    for row in windows:
        V = list(map(tuple, row))
        assert len(set(V)) == 10 and sorted(map(label, V)) == labels
        pairs = [(x, y) for x, y in combinations(V, 2) if d2(x, y) >= 32]
        # Verify the upper bound without using either marked endpoint.
        for x, y in pairs:
            assert all(d2(x, z) < 32 or d2(y, z) < 32 for z in V)
        # Now ask whether two occupied sites per row are possible
        # with the marked pair included. Repeated sites cost nothing.
        allowed = {x for x in V if all(x == z or d2(x, z) >= 32 for z in [zero, other])}
        choices.append([(x, y) for x, y in pairs if x in allowed and y in allowed])
    choices.sort(key=len)

    def fill(i, S):
        if i == len(choices):
            return True
        return any(
            fill(i + 1, S | {x, y})
            for x, y in choices[i]
            if all(v == w or d2(v, w) >= 32 for v in (x, y) for w in S)
        )

    assert not fill(0, set())


def orbit(T, G, visited):
    queue = [tuple(T)]

    def index(x, y, z):
        assert 0 <= x < y < z < 256 and x != 3 and y != 3 and z != 3
        return (x << 16) | (y << 8) | z

    start = index(*T)
    assert not visited[start]
    visited[start] = 1
    for x, y, z in queue:
        for g in G:
            t = tuple(sorted((g[x], g[y], g[z])))
            i = index(*t)
            if not visited[i]:
                visited[i] = 1
                queue.append(t)
    return len(queue)


def check(name="rows.jsonl"):
    assert label(zero) == 0 and label(other) == 3 and d2(zero, other) == 40
    G = list(maps())
    visited = bytearray(1 << 24)
    sizes = Counter()
    counts = Counter()
    for line in Path(name).read_text().splitlines():
        t, windows = json.loads(line)
        certificate(t, windows)
        s = orbit(t, G, visited)
        sizes[len(windows)] += 1
        counts[len(windows)] += s
    assert sum(visited) == sum(counts.values()) == comb(254, 3)
    print("orbit representatives", sum(sizes.values()), sorted(sizes.items()))
    print("supports", sum(counts.values()), sorted(counts.items()))
    print("window count at most", max(sizes))
    print("all membership, independence and shortage checks passed")


if __name__ == "__main__":
    check()
