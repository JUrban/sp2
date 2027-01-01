"""Verify extension, support and exact marginal. Python standard library only."""

import sys
import json
import lzma
from pathlib import Path
from itertools import combinations, permutations, product

if not __debug__:
    raise RuntimeError("Enable assertions")


def matrix(x, n):
    G = [[8 * int(i == j) for i in range(n)] for j in range(n)]
    for i in range(n):
        for j in range(i):
            G[i][j] = G[j][i] = x[i * (i - 1) // 2 + j]
    return G


def check(G):
    # Positive pivot and unnormalized Schur complement.
    while G:
        r = G[0]
        a = r[0]
        assert a > 0
        G = [[a * b - x[0] * c for b, c in zip(x[1:], r[1:])] for x in G[1:]]


def verify(p4, p5):
    tab = json.loads(Path(p4).read_text())
    assert tab["den"] == 8 and tab["N"] == 2500 and tab["values"] == [4, 2, 1, 0]
    D = {}
    w = []
    E = [(i, j) for i in range(4) for j in range(i)]
    for k, row in enumerate(tab["entries"]):
        assert len(row) == 7 and all(type(x) is int for x in row) and row[-1] > 0
        w.append(row[-1])
        G = matrix(row, 4)
        for perm in permutations(range(4)):
            for s in product((-1, 1), repeat=4):
                x = tuple(s[i] * s[j] * G[perm[i]][perm[j]] for i, j in E)
                assert D.setdefault(x, k) == k
    wt = [0] * len(w)
    data = Path(p5).read_bytes()
    if data.startswith(b"\xfd7zXZ"):
        data = lzma.decompress(data)
    V = json.loads(data)
    faces = list(combinations(range(5), 4))
    total = 0
    for row in V:
        assert len(row) == 11 and all(type(i) is int for i in row) and row[-1] > 0
        assert all(abs(i) in (0, 1, 2, 4) for i in row[:10])
        G = matrix(row, 5)
        check(G)
        for f in faces:
            x = tuple(G[f[i]][f[j]] for i, j in E)
            wt[D[x]] += row[-1]
        total += row[-1]
    assert total > 0 and sum(wt) == 5 * total
    assert all(x * sum(w) == y * 5 * total for x, y in zip(wt, w))
    print("four-slot orbits", len(w), "signed matrices", len(D))
    print("five-slot entries", len(V), "mass", total, "minimum", min(row[-1] for row in V))
    print("PASS positive five-slot extension and identical four-slot marginal")


if __name__ == "__main__":
    verify(*sys.argv[1:])
