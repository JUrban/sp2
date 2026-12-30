"""Build the 8416 neighbors in units of one sixth. Brute-force all pair tests with integers."""

from itertools import product, combinations
from functools import reduce
from operator import xor
from math import comb
import numpy as np


def dot(a, b):
    return (a & b).bit_count() % 2


def vectors():
    for j in range(16):
        for v in [-12, 12]:
            x = [0] * 16
            x[j] = v
            yield x
    for A in combinations(range(16), 4):
        if reduce(xor, A):
            continue
        for s in product([-6, 6], repeat=4):
            x = [0] * 16
            for i, v in zip(A, s):
                x[i] = v
            yield x
    for v in product([-3, 3], repeat=16):
        if v.count(-3) % 2 == 0 and not reduce(xor, (i for i in range(16) if v[i] < 0), 0):
            yield v


def outer():
    labels = [17, 35, 54, 71, 84, 101, 122, 242]
    for v in labels:
        a, b = divmod(v, 16)
        assert dot(a, b)
        for u in labels:
            if v != u:
                assert dot((v ^ u) // 16, (v ^ u) % 16)
        for parity in [0, 1]:
            H = [i for i in range(16) if dot(i, a) == parity]
            for signs in product([-4, 4], repeat=8):
                if signs.count(-4) % 2 == 0:
                    continue
                j = reduce(xor, (i for i, v in zip(H, signs) if v < 0), b)
                assert j not in H
                for d in [-8, 8]:
                    y = [0] * 16
                    for i, t in zip(H, signs):
                        y[i] = t
                    y[j] = d
                    yield y


if __name__ == "__main__":
    assert __debug__
    Y = list(vectors())
    assert len(Y) == 4320
    Y += list(outer())
    assert len(Y) == 8416
    X = np.array(Y, dtype=np.int32)
    norm = np.sum(X * X, axis=1)
    assert np.all(norm[:4320] == 144) and np.all(norm[4320:] == 192)
    counts = np.zeros((len(X), 2), dtype=np.int64)
    for i in range(0, len(X), 128):
        r = slice(i, i + 128)
        D = norm[r, None] + norm[None, :] - 2 * (X[r] @ X.T)
        for k in range(len(X[r])):
            assert D[k, i + k] == 0
            D[k, i + k] = 1000
        assert D.min() >= 144
        counts[r, 0] = np.sum(D[:, :4320] == 144, axis=1)
        counts[r, 1] = np.sum(D[:, 4320:] == 144, axis=1)
    print("4320 contacts and 4096 at squared distance 16/3.")
    print("All", comb(len(Y), 2), "pairs pass.")
    for A in (counts[:4320], counts[4320:]):
        U, m = np.unique(A, axis=0, return_counts=True)
        for (u, v), n in zip(U, m):
            print(n, "neighbors touch", u, "inner and", v, "outer neighbors.")
