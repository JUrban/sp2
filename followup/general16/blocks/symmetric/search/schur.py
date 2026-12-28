"""Orthogonal coordinates in Sym^n(End R^d), using row and column weights."""

from itertools import product, permutations, combinations, combinations_with_replacement
from math import comb, factorial, sqrt, prod
import numpy as np
from scipy import sparse
from functools import lru_cache, reduce
from time import perf_counter as tm
import sys


def comps(n, d):
    for cuts in combinations(range(n + d - 1), d - 1):
        a = (-1,) + cuts + (n + d - 1,)
        yield tuple(b - a - 1 for a, b in zip(a, a[1:]))


def order(x):
    return tuple(sorted(x, reverse=True))


def parts(n, d):
    return sorted({order(x) for x in comps(n, d)}, reverse=True)


def perms(m):
    return sorted(set(permutations(m)))


def dim(L):
    d = len(L)
    return prod(L[i] - L[j] + j - i for i, j in combinations(range(d), 2)) // prod(
        j - i for i, j in combinations(range(d), 2)
    )


def larger(L, m):
    return min(np.cumsum(L) - np.cumsum(m)) >= 0


@lru_cache(None)
def tables(m, n):
    if not m:
        return ((),)
    if len(m) == 1:
        return (n,)
    V = []
    for a in comps(m[0], len(n)):
        b = tuple(i - j for i, j in zip(n, a))
        if min(b) >= 0:
            V.extend(a + t for t in tables(m[1:], b))
    return tuple(V)


def principal(L):
    # products of upper left minors
    d = len(L)
    A = {(0,) * (d * d): 1}
    for l in range(1, d + 1):
        B = []
        for p in permutations(range(l)):
            J = tuple(d * i + p[i] for i in range(l))
            s = (-1) ** sum(p[i] > p[j] for i, j in combinations(range(l), 2))
            B.append((J, s))
        for _ in range(L[l - 1] - (L[l] if l < d else 0)):
            T = {}
            for t, c in A.items():
                if not c:
                    continue
                for J, s in B:
                    u = list(t)
                    for i in J:
                        u[i] += 1
                    u = tuple(u)
                    T[u] = T.get(u, 0) + s * c
            A = T
    z = np.array([A.get(t, 0) * sqrt(prod(factorial(i) for i in t)) for t in tables(L, L)])
    return z / np.linalg.norm(z)


@lru_cache(None)
def raising(m):
    P = []
    d = len(m)
    for i, j in combinations(range(d), 2):
        if not m[j]:
            continue
        mu = list(m)
        mu[i] += 1
        mu[j] -= 1
        idx = tuple(sorted(range(d), key=lambda p: -mu[p]))
        P.append((i, j, order(mu), idx))
    return P


@lru_cache(None)
def lower(m, n):
    # matrices giving a row lowering from a sorted predecessor into weight m
    d = len(m)
    T = tables(m, n)
    out = []
    for a, b, mu, idx in raising(m):
        source = tables(mu, n)
        loc = {t: i for i, t in enumerate(source)}
        I = []
        J = []
        W = []
        for i, t in enumerate(T):
            for k in range(d):
                p = a * d + k
                q = b * d + k
                if t[q] == 0:
                    continue
                v = list(t)
                v[p] += 1
                v[q] -= 1
                w = tuple(j for ii in idx for j in v[ii * d : ii * d + d])
                I.append(i)
                J.append(loc[w])
                W.append(sqrt(t[q] * (t[p] + 1)))
        out.append((mu, sparse.csr_matrix((W, (I, J)), shape=(len(T), len(source)))))
    return out


@lru_cache(None)
def transpose(m, n):
    D = len(n)
    loc = {t: i for i, t in enumerate(tables(m, n))}
    v = [loc[tuple(v for j in range(D) for v in x[j::D])] for x in tables(n, m)]
    return np.array(v)


class Transform:
    def __init__(self, n, d=3):
        self.n = n
        self.d = d
        self.weights = labels = parts(n, d)
        mats = {(m, k): [] for m in labels for k in labels}
        self.start = {}
        self.dim = {}
        self.records = {}
        self.sizes = []
        maxerror = 0
        for l in labels:
            A = {(l, l): principal(l)[:, None, None]}
            weights = [m for m in labels if larger(l, m)]
            deg = {l: 1}
            for m in weights[1:]:
                W = []
                for k in weights:
                    if k == m:
                        break
                    # k is previous in the list, as is every predecessor.
                    Y = []
                    for mu, D in lower(m, k):
                        if mu not in deg:
                            continue
                        V = A[mu, k]
                        Y.append(
                            (D @ V.reshape(V.shape[0], -1)).reshape(D.shape[0], deg[mu], deg[k])
                        )
                    Y = np.concatenate(Y, axis=1)
                    if k == l:
                        U, s, V = np.linalg.svd(Y[:, :, 0], full_matrices=False)
                        r = np.count_nonzero(s > 1.0e-7)
                        assert r and min(s[:r]) > 1.0e-4
                        P = V[:r].T / s[:r]
                        deg[m] = r
                    H = (Y.swapaxes(1, 2) @ P).swapaxes(1, 2).copy()
                    A[m, k] = H
                    A[k, m] = H[transpose(m, k)].swapaxes(1, 2)
                Y = []
                for mu, D in lower(m, m):
                    if mu not in deg:
                        continue
                    V = A[mu, m]
                    Y.append((D @ V.reshape(V.shape[0], -1)).reshape(D.shape[0], deg[mu], deg[m]))
                Y = np.concatenate(Y, axis=1)
                A[m, m] = (Y.swapaxes(1, 2) @ P).swapaxes(1, 2).copy()
            size = dim(l)
            assert sum(len(perms(m)) * deg[m] for m in weights) == size
            self.sizes.append(size)
            self.dim[l] = deg
            ofs = 0
            for m in weights:
                for z in perms(m):
                    self.start[l, z] = ofs
                    ofs += deg[m]
            for (m, k), v in A.items():
                mats[m, k].append(v.reshape(v.shape[0], -1))
        self.mats = {}
        for (m, k), L in mats.items():
            U = np.concatenate(L, axis=1)
            assert U.shape[0] == U.shape[1] == len(tables(m, k))
            e = np.max(abs(U.T @ U - np.eye(len(U))))
            maxerror = max(maxerror, e)
            if e > 1.0e-9:
                print("orth issue", m, k, e)
            assert e < 1.0e-6
            self.mats[m, k] = U
        self.err = maxerror
        assert sum(i * i for i in self.sizes) == comb(n + d * d - 1, n)
        for f in [tables, transpose, lower]:
            f.cache_clear()


if __name__ == "__main__":
    for n, d in [(4, 6), (4, 3), (8, 3), (12, 3), (16, 3)]:
        t = tm()
        T = Transform(n, d)
        print(n, d, T.err, len(T.mats), sum(z.size for z in T.mats.values()), tm() - t, flush=True)
