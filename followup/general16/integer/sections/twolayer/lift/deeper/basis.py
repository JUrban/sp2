"""Extra Fourier atoms, using signs and disjoint alternating pairs."""

from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement, combinations, product
from math import isqrt
from general import orbits
import os, sys
import numpy as np
import find


def norm(d):
    return sum(i * i for i in d) // 4


ZERO = (0,) * 8


def sub(d, x):
    i = d.index(x)
    return d[:i] + d[i + 1 :]


def pieces(d, n):
    if n == 0:
        yield (), d
        return
    for v in set(d):
        for xs, u in pieces(sub(d, v), n - 1):
            if not xs or v <= xs[0]:
                yield (v, *xs), u


def pairs(d, j):
    if not j:
        yield (), d
        return
    for y in set(combinations(d, 2)):
        if y[0] == y[1]:
            continue
        for xs, u in pairs(sub(sub(d, y[0]), y[1]), j - 1):
            if not xs or y <= xs[0]:
                yield (y, *xs), u


def profiles(d, s, h, j):
    if len(d) - d.count(0) < s + j:
        return
    for x, z in pieces(d, s):
        if 0 in x:
            continue
        for a, b in pairs(x, h):
            for u, v in pairs(z, j):
                yield a, b, u, v


def groups(k, maxentry=99, modes=1):
    B = {}
    for s in range(9):
        for h in range(s // 2 + 1 if modes >= 1 else 1):
            for j in range((8 - s) // 2 + 1):
                A = {}
                for d in orbits(k):
                    if d[-1] > maxentry:
                        continue
                    for y in profiles(d, s, h, j):
                        A[y] = norm(d)
                if A:
                    B[s, h, j] = dict(sorted(A.items()))
    return B


@lru_cache(None)
def axis(i, j, w):
    if not (i and j):
        assert not w
        return {(i + j,): 2 if i or j else 1}
    return {(abs(i - j),): 2, (i + j,): (-2 if w else 2)}


def mul(X, Y):
    r = Counter()
    for a, c in X.items():
        for b, d in Y.items():
            r[tuple(sorted(a + b))] += c * d
    return {x: v for x, v in r.items() if v}


@lru_cache(None)
def both(x, y, w):
    if not x:
        return {(): 1}
    r = Counter()
    for i, j in product(set(x), set(y)):
        r.update(mul(axis(i, j, w), both(sub(x, i), sub(y, j), w)))
    return {x: v for x, v in r.items() if v}


@lru_cache(None)
def pair(x, y, w):
    a, b = x
    c, d = y
    r = Counter(mul(axis(a, c, w), axis(b, d, w)))
    r.subtract(mul(axis(a, d, w), axis(b, c, w)))
    return {v: 2 * k for v, k in r.items() if k}


@lru_cache(None)
def transform(X, Y):
    a, b, u, v = X
    aa, bb, uu, vv = Y
    R = mul(both(b, bb, True), both(v, vv, False))
    for x, y in zip(a, aa):
        R = mul(R, pair(x, y, True))
    for x, y in zip(u, uu):
        R = mul(R, pair(x, y, False))
    return R


def bases(k, maxentry=99, modes=1):
    B = groups(k, maxentry, modes)
    for alpha, X in B.items():
        for beta, Y in B.items():
            if alpha > beta:
                continue
            base = [(x, y) for x in X for y in Y if X[x] + Y[y] <= k]
            if base:
                yield (alpha, beta), base


def tables(k, maxentry=99, modes=1):
    D = set()
    out = {}
    for ab, base in bases(k, maxentry, modes):
        m = len(base)
        T = {}
        for i, (x, y) in enumerate(base):
            for j in range(i + 1):
                r, t = base[j]
                for a, p in transform(x, r).items():
                    for b, q in transform(y, t).items():
                        d = (a, b) if a <= b else (b, a)
                        if d not in T:
                            T[d] = np.zeros((m, m), dtype=np.int64)
                        T[d][i, j] += p * q
                        T[d][j, i] = T[d][i, j]
        C = T[ZERO, ZERO]
        assert np.all(np.diag(C) > 0) and np.count_nonzero(C) == m
        if any(ab[0] + ab[1]):
            assert not np.any(sum(T.values()))
        out[ab] = base, T
        D.update(T)
    return sorted(D, key=lambda d: (sum(map(norm, d)), d)), out


if __name__ == "__main__":
    find.norm = norm
    find.tables = lambda k: tables(k, int(os.getenv("WIDTH", "8")), int(os.getenv("MODE", "1")))
    for q in sys.argv[1:]:
        find.solve(
            int(q),
            os.getenv("WD", "ext"),
            float(os.getenv("SCALE", ".35")),
            1.0,
            float(os.getenv("REG", "1e-12")),
            os.getenv("VERBOSE", "") != "",
        )
