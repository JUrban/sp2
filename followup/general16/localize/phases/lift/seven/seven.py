from geometry import *
from caps import shells, oriented
from functools import reduce
from itertools import product, combinations
from operator import xor
from pathlib import Path
import numpy as np
import sys, os, time

S = (1, 2, 4, 8, 15)
D = np.array([6] + [2 * int(i in S) for i in range(1, 16)], dtype=np.int16)
h = int(tag(D))
log = Path(os.environ["LV"])


def moves():
    D0 = D.tolist()
    I = range(16)
    A = np.eye(16, dtype=np.int16)

    # S5
    def order(p):
        return [reduce(xor, (p[j] for j in range(4) if (i >> j) & 1), 0) for i in I]

    G = [A[order([2, 4, 8, 15])], A[order([2, 1, 4, 8])]]
    F = []
    for x in sorted(a for a in labels if not (a & mask([0, *S]))):
        if not x:
            continue
        if all((x ^ b) > x for b in F):
            F.append(x)
    assert len(F) == 5
    G += [np.diag([1 - 2 * (m >> i & 1) for i in I]) for m in F]
    reps = frames()[[singular.index(1 << j) for j in range(8)], 0, :]
    moves = []
    for m in G:
        assert np.all(D @ m == D)
        H = [int(tag(r)) for r in reps @ m]
        perm = [reduce(xor, [v for j, v in enumerate(H) if i >> j & 1], 0) for i in range(256)]
        assert sorted(perm) == list(range(256)) and perm[h] == h
        moves.append(perm)
    moves.append([x ^ h for x in range(256)])
    return moves


def reps():
    G = moves()
    seen = bytearray(1 << 24)

    def ix(t):
        x, y, z = t
        return (x << 16) | (y << 8) | z

    for t in combinations([i for i in range(1, 256) if i != h], 3):
        if seen[ix(t)]:
            continue
        Q = [t]
        seen[ix(t)] = 1
        for x, y, z in Q:
            for g in G:
                v = tuple(sorted([g[x], g[y], g[z]]))
                j = ix(v)
                if not seen[j]:
                    seen[j] = 1
                    Q.append(v)
        yield t, len(Q)


if __name__ == "__main__":
    print("D", D, h, flush=True)
    with open(log / "cases", "w") as f:
        for t, n in reps():
            print(*t, n, file=f)
    print("orbits", len(open(log / "cases").readlines()))
