from itertools import product, permutations
from math import comb, sqrt
from functools import reduce
from scipy import sparse
import numpy as np
from time import perf_counter as tm
import sys, os


def kron(L):
    return reduce(np.kron, L)


def pair(k):
    m = k + 2
    f = k + 1
    configs = []
    W = []
    rows = []

    def add(a, b, c, n):
        configs.append((a, b, c))
        W.append(n)

    for i in range(k + 1):
        for j in range(k + 1):
            for h in range(max(0, i + j - k), min(i, j) + 1):
                add(i, j, i + j - 2 * h, comb(k, i) * comb(i, h) * comb(k - i, j - h))
        add(f, i, f, (1 << k) * comb(k, i))
        add(i, f, f, (1 << k) * comb(k, i))
        add(f, f, i, (1 << k) * comb(k, i))
    d = len(W)
    X = np.zeros((d, d))
    W = np.array(W, float)
    row = 0
    dims = []
    multiplicities = []
    for l in range(k // 2 + 1):
        N = k - 2 * l
        mult = comb(k, l) - (comb(k, l - 1) if l else 0)
        I = list(range(l, k + 1 - l)) + ([f] if l == 0 else [])
        dims.append(len(I))
        multiplicities.append(mult)
        for i, j in product(I, repeat=2):
            for col, (s, t, u) in enumerate(configs):
                if s != i or t != j:
                    continue
                if i == f or j == f:
                    if i == j:
                        z = comb(k, u)
                    else:
                        z = sqrt((1 << k) * comb(k, min(i, j)))
                else:
                    a = i - l
                    b = j - l
                    z = 0.0
                    for h in range(l + 1):
                        for p in range(max(0, a + b - N), min(a, b) + 1):
                            if 2 * h + a + b - 2 * p == u:
                                z += (
                                    (-1) ** h
                                    * comb(l, h)
                                    * comb(N, a)
                                    * comb(a, p)
                                    * comb(N - a, b - p)
                                )
                    z /= sqrt(comb(N, a) * comb(N, b))
                X[row, col] = z * sqrt(mult)
            rows.append((l, i, j))
            row += 1
    for v in range(1, k + 1):
        mult = comb(k, v)
        dims.append(1)
        multiplicities.append(mult)
        for col, (s, t, u) in enumerate(configs):
            if s == t == f:
                X[row, col] = sqrt(mult) * sum(
                    (-1) ** i * comb(v, i) * comb(k - v, u - i) for i in range(u + 1)
                )
        rows.append((-v, f, f))
        row += 1
    X /= np.sqrt(W[None, :])
    assert np.abs(X @ X.T - np.eye(d)).max() < 1.0e-10
    assert W.sum() == (2 ** (k + 1)) ** 2
    assert np.dot(dims, multiplicities) == 2 ** (k + 1)
    return dict(
        X=X,
        w=W.astype(int),
        types=np.array(configs),
        idx=np.array(rows),
        dims=dims,
        mult=multiplicities,
        m=k + 2,
    )


def matrix_layout(items):
    ds = [item["dims"] for item in items]
    a, b, c = [sum(x * x for x in d) for d in ds]
    offsets = [np.cumsum([0] + [z * z for z in d]) for d in ds]
    groups = {}
    original = []
    for i, j, k in product(*[range(len(d)) for d in ds]):
        m, n, l = [d[v] for d, v in zip(ds, (i, j, k))]
        r = m * n * l
        A, B, C = [o[v] + np.arange(d[v] ** 2) for d, o, v in zip(ds, offsets, (i, j, k))]
        row = (
            ((A[:, None, None] * b + B[None, :, None]) * c + C)
            .reshape(m, m, n, n, l, l)
            .transpose(0, 2, 4, 1, 3, 5)
            .reshape(r, r)
        )
        groups.setdefault(r, []).append(row)
        original.append((i, j, k, r))
    dims = []
    maps = []
    for r, L in sorted(groups.items(), reverse=True):
        dims.append((r, len(L)))
        maps.append(np.array(L).ravel())
    return np.concatenate(maps).astype(np.int32), dims


class Scheme:
    def __init__(self, blocks=(4, 4, 8)):
        self.blocks = np.array(blocks)
        I = [pair(u) for u in blocks]
        self.items = I
        X = [i["X"] for i in I]
        self.X = X
        self.layout, self.dims = matrix_layout(I)
        self.size = len(self.layout)
        self.w = kron([i["w"] for i in I])
        self.N = 2 ** (sum(blocks) + len(blocks))
        self.mult = np.array([i["m"] for i in I])
        self.n = np.prod(self.mult)
        q = np.array(list(product(*[range(m) for m in self.mult])))
        self.isok = np.where(q <= self.blocks, q, self.blocks * 0.25).sum(1) >= 4
        self.q = q
        t = [i["types"] for i in I]
        T = (
            (t[0][:, None, None, :] * self.mult[1] + t[1][None, :, None, :]) * self.mult[2]
            + t[2][None, None, :, :]
        ).reshape(-1, 3)
        self.T = T
        self.cnt = np.bincount(T[:, 2], weights=self.w) / self.N
        assert self.cnt[0] == 1
        self.valid = self.isok[T].all(1)
        code = np.sort(T, axis=1)
        unique, self.orbit, self.reps = None, None, None
        self.orbits, self.index, self.orbit, self.norb = np.unique(
            code @ np.array([self.n**2, self.n, 1]),
            return_index=True,
            return_inverse=True,
            return_counts=True,
        )
        self.orbit = self.orbit.astype("int32")
        self.no = len(self.orbits)
        self.active = self.valid[self.index]
        assert np.all(self.w == self.w[self.index[self.orbit]])
        print(
            "shape",
            self.n,
            self.size,
            "orbits",
            self.no,
            sum(self.active),
            "dim",
            self.dims[:12],
            flush=True,
        )


if __name__ == "__main__":
    s = Scheme()
