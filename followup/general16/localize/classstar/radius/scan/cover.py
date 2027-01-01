"""Verify the covers for the ten overloaded stars and tabulate joint counts."""

from gridspace import Board
from pathlib import Path
from fractions import Fraction as Q
import lzma
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")


def check(file, X, goal):
    # Each edge is a forbidden pair. Integer dots of doubled vectors.
    G = X @ X.T > 8
    for i in range(len(G)):
        G[i, i] = False
    degrees = [Q(0) for _ in X]
    budget = Q(0)
    count = [0, 0, 0]

    def clique(row):
        assert len(row) > 0
        for i, k in enumerate(row):
            assert all(G[k, l] for l in row[:i])

    with lzma.open(file, "rt") as f:
        for line in f:
            a, b, z, *row = map(int, line.split())
            assert a > 0 and b > 0 and z in (1, 2)
            assert all(0 <= j < len(G) for j in row)
            if z == 1:
                clique(row)
            else:
                assert len(row) == 11
                clique(row[:5])
                clique(row[5:10])
                assert G[row[4], row[9]]
                assert all(G[row[10], row[k]] for k in (0, 1, 2, 3, 5, 6, 7, 8))
            weight = Q(a, b)
            for k in row:
                degrees[k] += weight
            budget += z * weight
            count[z] += 1
    assert min(degrees) >= 1 and budget == goal
    print("  clique / paired / cost", count[1], count[2], budget, flush=True)


if __name__ == "__main__":
    p = Board()
    for u, v in [(u, v) for u in range(1, 5) for v in range(1, u + 1)] + [(1, 16)]:
        X, l, cnt = p.case(u, v)
        if "--joint" in sys.argv:
            for (k, m, n), z in sorted(cnt.items()):
                print("  joint", u, v, k, m, n, z)
        elif v <= 4:
            check(Path(__file__).parent / "covers" / f"{u}{v}.xz", X, int(l.sum()))
    print("PASS")
