"""Exact check of the two order-two Fourier moments on both even grids.

Coordinates are doubled. No floating point arithmetic is used. Requires NumPy.
The proof in the paper does not need this test.
"""

import itertools
from math import prod

import numpy as np


def integral(n, k):
    for sub in itertools.combinations(range(n), k):
        for signs in itertools.product((-2, 2), repeat=k):
            row = [0] * n
            for i, a in zip(sub, signs):
                row[i] = a
            yield row


def shells(n):
    for v in integral(n, 2):
        yield v
    for v in integral(n, 4):
        yield v
    for v in integral(n, 1):
        yield [a * 2 for a in v]
    for v in itertools.product((-1, 1), repeat=n):
        if prod(v) == 1:
            yield list(v)
        elif n == 8:
            for i in range(n):
                yield list(v[:i]) + [3 * v[i]] + list(v[i + 1 :])


def direct_sum():
    e = list(shells(8))
    roots = [x for x in e if sum(t * t for t in x) == 8]
    assert len(roots) == 240
    for x in e:
        yield [0] * 8 + x
        yield x + [0] * 8
    for x in roots:
        for y in roots:
            yield x + y


def classes(v):
    """Class in D_n^+ / 2 D_n^+ in a binary basis.

    Use the basis h, e_2-e_3,...,e_{n-1}-e_n,2e_n.
    It has determinant one by expansion in column 1.
    """
    assert np.all(v % 2 == v[:, :1] % 2)
    assert np.all(v.sum(axis=1) % 4 == 0)
    # h, e_2-e_3,...,e_{n-1}-e_n,2e_n, pairing with ORIGINAL coordinates
    t = v.sum(axis=1) // 4
    for k in range(1, v.shape[1] - 1):
        t = 2 * t + ((v[:, k] - v[:, k + 1]) // 2 % 2)
    return 2 * (t % (1 << (v.shape[1] - 1))) + v[:, -1] % 2


def transform(a):
    assert a.dtype == np.int64
    for bit in range(16):
        t = a.reshape(-1, 2, 1 << bit, a.shape[-1])
        x = t[:, 0].copy()
        t[:, 0] += t[:, 1]
        t[:, 1] = x - t[:, 1]


def check(name, points, index):
    y = np.array(list(points), dtype=np.int64)
    assert len(np.unique(y, axis=0)) == len(y) == 62400
    i, j = np.triu_indices(16)
    n = (y * y).sum(axis=1)
    groups = index(y)
    # D16+ has 240 root classes, doubled axes in one class, 2 classes
    # per four-support and 16384 opposite half-sign pairs.
    # E8^2 uses two copies of 255 classes and 120 x 120 root pairs.
    assert len(np.unique(groups)) == (20265 if name == "D16+" else 14910)
    print(name, "represented classes", len(np.unique(groups)))
    zero = None
    for r, count, value, scalar in [(2, 480, -32, -4), (4, 61920, 480, 120)]:
        w = n == 4 * r
        assert w.sum() == count
        p = y[w]
        # All prefix sums bounded by 16 * 61920.
        table = np.zeros((65536, 137), dtype=np.int64)
        np.add.at(table[:, 0], groups[w], 1)
        np.add.at(table[:, 1:], groups[w], p[:, i] * p[:, j])
        transform(table)
        if zero is None:
            zero = table[:, 0] == -32
            assert np.count_nonzero(zero) == (12870 if name == "D16+" else 18225)
            assert table[:, 0].min() == -32
        assert np.all(table[zero, 0] == value)
        assert np.all(table[zero, 1:] == 4 * scalar * (i == j))
        print(
            name,
            "shell",
            r,
            "vectors",
            count,
            "zeros",
            int(zero.sum()),
            "sum",
            value,
            "moment",
            scalar,
            "I",
        )
    print("PASS", name)


if __name__ == "__main__":
    check("D16+", shells(16), classes)
    check("E8+E8", direct_sum(), lambda v: classes(v[:, :8]) * 256 + classes(v[:, 8:]))
