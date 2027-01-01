"""Try two directions per singular frame of an odd-radical three-space."""

from itertools import product, permutations, combinations
from collections import Counter
import numpy as np


def gram(m):
    # normalize signs on a spanning tree
    free = [(1, i) for i in [3, 4, 5]] + [(i, j) for i in (2, 3) for j in (4, 5)]
    G = 4 * np.eye(6, dtype=int)
    for i, j in combinations(range(6), 2):
        if i // 2 != j // 2:
            G[i, j] = G[j, i] = (-1) ** ((m >> free.index((i, j))) & 1) if (i, j) in free else 1
    return G


def grouprep(G):
    A = []
    for p in permutations(range(3)):
        for t in product(range(2), repeat=3):
            idx = [2 * p[i] + (k ^ t[i]) for i in range(3) for k in range(2)]
            g = G[np.ix_(idx, idx)]
            sign = np.array([1, g[1, 2] * g[0, 2], *g[0, 2:]])
            y = sign * g * sign[:, None]
            A.append(y.tobytes())
    return min(A)


V = np.array(list(product([0, 1], repeat=6)))


def matrix(G):
    W = V @ G @ V.T
    return W.diagonal()[:, None] + W.diagonal()[None, :] - 2 * W


def search(D, limit=9):
    nb = [int.from_bytes(np.packbits(row >= 8, bitorder="little").tobytes(), "little") for row in D]
    n = len(nb)
    counts = Counter()

    def visit(V, chosen):
        if len(chosen) >= limit:
            return chosen
        while V and len(chosen) + V.bit_count() >= limit:
            i = (V & -V).bit_length() - 1
            V ^= 1 << i
            r = visit(V & nb[i], chosen + [i])
            if r:
                return r

    return visit((1 << n) - 1, [])


def reps():
    seen = set()
    for m in range(128):
        G = gram(m)
        h = grouprep(G)
        if h in seen:
            continue
        seen.add(h)
        yield m, G


if __name__ == "__main__":
    for m, G in reps():
        D = matrix(G)
        if not np.all(D + 10 * np.eye(64) >= 4):
            continue
        count = sum(
            1
            for i, j in combinations(range(3), 2)
            if G[2 * i : 2 * i + 2, 2 * j : 2 * j + 2].prod() == -1
        )
        print(m, count, np.count_nonzero(D < 8), search(D))
