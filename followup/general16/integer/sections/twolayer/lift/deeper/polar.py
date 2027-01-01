"""A conditional outer simplex for the symmetric elementary functions."""

from collections import Counter
from itertools import product, combinations, permutations, combinations_with_replacement
from math import comb, factorial, prod
from functools import lru_cache
from fractions import Fraction as Q
import numpy as np
from general import orbits
import sys, os


@lru_cache(None)
def size(d):
    return factorial(len(d)) // prod(factorial(k) for k in Counter(d).values())


@lru_cache(None)
def element(d):
    # m_d in elementary symmetric coefficients by multiplying by the last column
    if not any(d):
        return {(): 1}
    p = sum(i > 0 for i in d)
    old = tuple(max(0, i - 1) for i in d)
    C = Counter()
    for I in combinations(range(8), p):
        v = list(old)
        for i in I:
            v[i] += 1
        C[tuple(sorted(v))] += 1
    assert C[d] * size(old) == size(d)
    R = Counter({(*k, p): z for k, z in element(old).items()})
    for v, y in C.items():
        if v == d:
            continue
        w, r = divmod(y * size(old), size(v))
        assert not r
        for k, z in element(v).items():
            R[k] -= w * z
    return {k: v for k, v in R.items() if v}


@lru_cache(None)
def cheb(m):
    if m < 2:
        return {0: 1}
    if m == 2:
        return {1: 1}
    if m == 3:
        return {0: -1, 1: 2}
    v = Counter({i + 1: 2 * y for i, y in cheb(m - 2).items()})
    v.subtract(cheb(m - 4))
    return v


@lru_cache(None)
def expression(d):
    C = Counter()
    for row in product(*(cheb(m).items() for m in d)):
        k, z = zip(*row)
        C[tuple(sorted(k))] += prod(z)
    R = Counter()
    for c, u in C.items():
        for k, v in element(c).items():
            R[k] += Q(v * u, size(c))
    return {k: v for k, v in R.items() if v}


def evale(U):
    T = np.zeros((len(U), 9))
    T[:, 0] = 1.0
    for y in U.T:
        T[:, 1:] += T[:, :-1] * y[:, None]
    return T


def evalx(C, X):
    S = evale(2 * X**2 - 1)
    Y = np.zeros((len(X), len(C)))
    for i, d in enumerate(C):
        for k, v in expression(d).items():
            Y[:, i] += float(v) * S[:, k].prod(axis=1)
        if d[0] % 2:
            Y[:, i] *= X.prod(axis=1)
    return Y


class Polar:
    def __init__(self, C, m=4):
        self.m = m
        self.C = C
        self.phase = np.array([(d[0] % 2) for d in C], bool)
        self.w = np.array(list(combinations_with_replacement(range(8), m)))
        B = {}
        self.mat = []
        for i, d in enumerate(C):
            for k, v in expression(d).items():
                assert len(k) <= m
                key = (0,) * (m - len(k)) + k
                B.setdefault(key, len(B))
                self.mat.append((i, B[key], float(v)))
        self.mem = list(B)

    def data(self, U):
        E = evale(U)[self.w]
        Y = np.zeros((len(E), len(self.mem)))
        I = np.arange(self.m)
        for i, k in enumerate(self.mem):
            p = np.array(sorted(set(permutations(k))))
            Y[:, i] = E[:, I, p].prod(axis=2).mean(axis=1)
        Z = np.zeros((len(E), len(self.C)))
        for i, j, v in self.mat:
            Z[:, i] += v * Y[:, j]
        return Z

    def at(self, x):
        # x = geometric mean of |cos half angle|^2
        B = np.array([[-1 + 2 * x ** (8 / k)] * k + [1.0] * (8 - k) for k in range(1, 9)])
        V = self.data(B)
        V[:, self.phase] *= x**4
        if x == 0:
            return V
        W = V.copy()
        W[:, self.phase] *= -1
        return np.vstack([V, W])


def test(R, m, path):
    C = sorted(orbits(R), key=lambda d: sum(v * v for v in d))
    S = np.load(path)["M"]
    z = np.where((abs(S) > 1.0e-9).any(axis=1))[0]
    M = S[np.ix_(z, z)]
    T = Polar([C[i] for i in z], m)
    for x, y in [(0, 0), (0, 1), (0.5, 0.5), (0.5, 0), (0.5, 1), (0.1, 0), (0.6, 0.9)]:
        A = T.at(x)
        B = A if x == y else T.at(y)
        V = A @ M @ B.T
        i, j = np.unravel_index(V.argmin(), V.shape)

        def fmt(i):
            return ("+" if i < len(T.w) else "-") + "".join(str(v + 1) for v in T.w[i % len(T.w)])

        print(x, y, V.min(), fmt(i), fmt(j), np.count_nonzero(V < -1.0e-8))


if __name__ == "__main__":
    test(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3])
