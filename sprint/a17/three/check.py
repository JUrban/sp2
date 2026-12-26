"""Finite checks for the three-axis split. Only NumPy and exact arithmetic."""
from itertools import combinations_with_replacement, islice
from math import comb
from pathlib import Path
import sys

import numpy as np

import check_scalar
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check_line14 import CUTS, I, weights, circle_mesh, rounding_check

TEMPLATES = [
    (0, 0, 0, 0, 1, 1, 1, 1, 1, 1),
    (7, 3, 3, 3, 3, 3, 3, 2, 2, 0),
    (2, 2, 2, 5, 2, 2, 5, 2, 2, 2),
    (11, 4, 4, 3, 4, 4, 3, 4, 8, 8),
    (3, 1, 1, 2, 1, 1, 2, 1, 3, 3),
    (1, 1, 2, 2, 1, 2, 2, 2, 2, 5),
    (2, 2, 4, 4, 2, 4, 4, 1, 1, 6),
    (9, 9, 4, 3, 9, 4, 3, 16, 5, 8),
]
BALANCED = (6, 6, 7, 7, 6, 7, 7, 7, 7, 6)


def check_counts(W):
    """Bound 9 lambda dot b using the triangle and pair caps."""
    triangle = W[:, [0, 1, 4]]
    cross = W[:, [2, 3, 5, 6, 7, 8]]
    cap = 27*(triangle.sum(axis=1)-triangle.min(axis=1)+W[:, 9])
    cap += 11*cross.sum(axis=1)
    batches = combinations_with_replacement(range(10), 11)
    survivors = []
    count = 0
    while True:
        batch = list(islice(batches, 8192))
        if not batch:
            break
        count += len(batch)
        x = CUTS[np.array(batch, dtype=I)].sum(axis=1)
        for start in range(0, len(W), 12):
            if not len(x):
                break
            block = slice(start, start+12)
            gap = 9*(x-8) @ W[block].T + cap[block]
            x = x[(gap > 0).all(axis=1)]
        survivors.extend(tuple(map(int, row)) for row in x)
    assert count == comb(20, 9)
    assert survivors == [BALANCED]
    print("Multisets", count, "survivors", survivors, flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    check_scalar.check()
    W = weights(TEMPLATES)
    assert len(W) == 225
    print("Weights", len(W), flush=True)
    check_counts(W)
    d, s = circle_mesh()
    f = np.array(check_scalar.VALUES, dtype=I)
    rounding_check(W, f, d, s, None, None, None)


if __name__ == "__main__":
    main()
