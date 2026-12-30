"""Exact force equations for arbitrary matchings on the Fano triples with two signs."""

from itertools import combinations, permutations, product
from pathlib import Path
from collections import Counter

if not __debug__:
    raise RuntimeError("Enable assertions")

tri = [p for p in combinations(range(1, 8), 3) if p[0] ^ p[1] ^ p[2] == 0]
assert len(tri) == 7


def linear():
    for a, b, c in permutations(range(1, 8), 3):
        if a ^ b ^ c:
            f = [0, a, b, a ^ b, c, a ^ c, b ^ c, a ^ b ^ c]
            yield tuple(tri.index(tuple(sorted(f[i] for i in p))) for p in tri)


def group():
    code = {tuple(sum(x[i - 1] for i in t) % 2 for t in tri) for x in product(range(2), repeat=7)}
    assert len(code) == 16
    for f in linear():
        for z in code:
            yield tuple(2 * f[i // 2] + ((i % 2) ^ z[i // 2]) for i in range(14))


def label(m):
    return tuple(sorted(min(a, b) * 16 + max(a, b) for a, b in zip(m[::2], m[1::2])))


def vectors(m):
    # First seven coordinates in ordinary units, last seven in units of 1/sqrt(2).
    Z = []
    for j, k in enumerate(m):
        p = tuple((-1) ** j * int(i == j // 2) for i in range(7))
        for a, b in product([-1, 1], repeat=2):
            v = [0] * 7
            for i, w in zip(tri[k // 2], (a, b, (2 * (k % 2) - 1) * a * b)):
                v[i - 1] = w
            Z.append(p + tuple(v))
    return Z


def check(m, den, weights):
    Z = vectors(m)
    assert len(set(Z)) == 56
    assert den > 0 and min(weights) >= 0
    assert all(sum(x[i] for x in Z) == 0 for i in range(14))
    for j in range(14):
        assert all(sum(x[i] for x in Z[j * 4 : j * 4 + 4]) == 0 for i in range(7, 14))

    def flip(g, x):
        return x[:7] + tuple(z * (-1) ** ((i & g).bit_count()) for i, z in enumerate(x[7:], 1))

    action = [[Z.index(flip(g, x)) for x in Z] for g in range(8)]

    def key(i, j):
        return min(min(p[i], p[j]) * 56 + max(p[i], p[j]) for p in action)

    edges = {}
    for i, j in combinations(range(56), 2):
        t = sum((2 if k < 7 else 1) * Z[i][k] * Z[j][k] for k in range(14))
        assert t <= 1
        if t == 1:
            edges[i, j] = key(i, j)
    values = dict(zip(sorted(set(edges.values())), weights, strict=True))
    forces = [[0] * 14 for x in Z]
    for (i, j), k in edges.items():
        w = values[k]
        for t in range(14):
            z = w * (Z[i][t] - Z[j][t])
            forces[i][t] += z
            forces[j][t] -= z
    assert all(
        row == [den * (24 if k < 7 else 20) * z for k, z in enumerate(x)]
        for row, x in zip(forces, Z, strict=True)
    )


def run():
    G = list(group())
    assert len(set(G)) == 2688 and all(sorted(p) == list(range(14)) for p in G)
    marks = set()
    counts = Counter()
    for line in Path(__file__).with_name("matchings.txt").read_text().splitlines():
        p, d, *w = line.split()
        m = tuple(int(i, 16) for i in p)
        assert sorted(m) == list(range(14))
        check(m, int(d), list(map(int, w)))
        orb = {label([g[j] for j in m]) for g in G}
        assert marks.isdisjoint(orb)
        marks.update(orb)
        counts[len(orb)] += 1
    assert len(marks) == 135135
    print("Matchings and representatives", len(marks), sum(counts.values()))
    print("Orbit sizes and counts", *sorted(counts.items()))
    print("All 56 force equations in 14 coordinates checked for each representative")


if __name__ == "__main__":
    run()
