"""Build the 8416 neighbors in units of one sixth. Copied from angular/soft/annulus.py."""

from itertools import product, combinations
from functools import reduce
from operator import xor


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
