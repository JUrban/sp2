"""Primal iteration for two blocks. Imports the earlier affine and PSD projections."""

from drl import DR
from dec import read
from scipy import sparse
import sys
from collections import Counter
import numpy as np


def fold(a, b):
    v = np.maximum(a, b)
    return (v * (v + 1) // 2 + np.minimum(a, b)).astype("i")


def comb(D):
    out = []
    N = sum(d * d for d in D)
    offs = np.cumsum([0] + [d * d for d in D])

    def add(d, rows):
        if not d:
            return
        out.append((d, rows))

    for k, d in enumerate(D):
        for l in range(k):
            e = D[l]
            I, J = np.indices((d, e)).reshape(2, -1)
            idx = (offs[k] + d * I[:, None] + I) * N + (offs[l] + e * J[:, None] + J)
            add(d * e, [(idx.ravel(), np.full(idx.size, 2**0.5))])
        for h in (0, 1):
            I, J = np.triu_indices(d, h)
            w = np.where(I == J, 1 / np.sqrt(2), 1.0)
            idx = (offs[k] + d * I[:, None] + I) * N + (offs[k] + d * J[:, None] + J)
            alt = (offs[k] + d * I[:, None] + J) * N + (offs[k] + d * J[:, None] + I)
            g = (w[:, None] * w).ravel()
            add(len(I), [(idx.ravel(), g), (alt.ravel(), (-1) ** h * g)])
    out.sort(key=lambda t: -t[0])
    x = []
    y = []
    z = []
    p = 0
    for d, rows in out:
        for i, v in rows:
            x.append(p + np.arange(d * d, dtype="i"))
            y.append(i)
            z.append(v)
        p += d * d
    assert p == N * (N + 1) // 2
    J = sparse.csr_matrix(
        (np.concatenate(z), (np.concatenate(x), np.concatenate(y))), shape=(p, N * N)
    )
    return sorted(Counter(d for d, _ in out).items(), reverse=True), J


class Sym:
    def __init__(self):
        b = np.load("dec.npz")
        F = sparse.csr_matrix(b["F"])
        G = F.transpose().tocsr()
        n = F.shape[0]
        self.dims, J = comb(b["dims"])
        self.layout = np.arange(J.shape[0], dtype="i")
        a, c = np.tril_indices(n)
        self.size = len(a)
        C, N, R, S, L = read()
        self.w = N[a].astype("d") * N[c] * (1 + (a != c))
        self.N = 4096**2
        # First pair indices are orbits on one site.
        Q, I = np.unique(L[:, 0], return_inverse=True)
        assert Q[0] == 0
        weights = np.array([i.bit_count() for i in range(256)])
        z = np.arange(4096)
        dist = weights[C[z >> 8]] / 4 + weights[z & 255 & ~C[z >> 8]]
        d = dist[R[Q] >> 12]
        assert np.all(dist == d[I])
        p, q = np.tril_indices(len(Q))
        self.cost = d[p] + d[q]
        self.isok = self.cost >= 4
        self.n = len(p)
        self.cnt = (np.bincount(I)[p] * np.bincount(I)[q] * (1 + (p != q))).astype(float)
        T = I[np.stack((R >> 12, R & 4095, (R >> 12) ^ (R & 4095)), axis=1)]
        self.T = fold(T[a], T[c])
        assert np.all(np.bincount(self.T[:, 2], weights=self.w) == self.cnt * self.N)
        self.valid = self.isok[self.T].all(1)
        low = fold(S[a], S[c]).min(1)
        self.index, self.orbit, self.norb = np.unique(low, return_inverse=True, return_counts=True)
        self.no = len(self.index)
        self.orbit = self.orbit.astype("i")
        self.active = self.valid[self.index]
        assert np.all(self.w == self.w[low])
        assert np.all(self.valid == self.valid[low])
        self.X = []
        g = np.where(a == c, 1.0, 2**-0.5)

        def fwd(y):
            ans = []
            for row in y:
                X = np.empty((n, n))
                X[a, c] = X[c, a] = row * g
                Y = F @ (F @ X).T.copy()
                ans.append(J @ Y.ravel())
            return np.array(ans)

        H = J.T.tocsr()

        def bwd(y):
            ans = []
            for row in y:
                Z = (H @ row).reshape(n, n)
                X = G @ (G @ Z).T.copy()
                ans.append((X[a, c] + X[c, a]) * np.where(a == c, 0.5, 2**-0.5))
            return np.array(ans)

        self.fw = fwd
        self.bw = bwd
        print("dims", self.dims[:6], "vars", self.size, "good", sum(self.active), "n", self.n)
        v = np.random.default_rng(16).normal(size=(1, self.size))
        w = self.fw(v)
        y = self.bw(w)
        print("test", np.max(abs(y - v)), np.linalg.norm(w) / np.linalg.norm(v))
        assert np.max(abs(y - v)) < 1e-8


class Move(DR):
    def unitary(self, L):
        return self.s.bw if hasattr(self, "fw") else self.s.fw


if __name__ == "__main__":
    s = Sym()
    g, step, n, rel = map(float, sys.argv[1:5])
    D = Move(s, g)
    if len(sys.argv) > 6:
        V = np.load(sys.argv[6])["V"]
    else:
        V = D.start()
    print(
        "first", D.project(V, True), D.project(D.project(V), True), np.max(abs(D.affine(V, 0) - V))
    )
    D.iterate(int(n), step, rel, log=25, out=sys.argv[5], V=V)
