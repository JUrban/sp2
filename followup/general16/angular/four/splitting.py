"""Experiment with affine and conic projections in packed coordinates."""

import time, os, sys
import numpy as np
from scipy import sparse
from scipy.linalg import cho_factor, cho_solve
from blocks import Array, grids
from search import Test, rows
from extra import apply


def param(k, v):
    return float(os.getenv(k, v))


class Split:
    def __init__(self, test):
        self.test = test
        self.t0 = time.perf_counter()
        r = test.r
        m = r.m
        s = test.nvar
        eq = test.E.tocsr()
        diag = np.r_[np.full(m, m), np.full(r.kt, r.kt), np.full(r.kq, r.kq)] * param("PROB", 1.0)
        L = [sparse.diags(diag)]
        rhs = [np.zeros(s)]
        self.groups = {}
        start = s
        self.scale = [diag]
        self.keys = []
        for key, n, M, f, sl, c in test.blocks:
            if key[0] == "pair":
                sc = param("SC0", 1.0)
            if key[0] == "tri":
                sc = m * param("SC1", 1.0)
            if key[0] == "anc":
                sc = m**3 * param("SC2", 1.0)
            if key[0] == "global":
                sc = m * param("SC3", 1.0)
            if key[0] == "global":
                sc *= param("GROW", 1.0) ** sum(key[1:])
            a = param("BAL", "0")
            w = c**a * sc ** (1 - a)
            L.append(sparse.diags(w) @ M)
            rhs.append(f * w)
            self.scale.append(w)
            self.groups.setdefault(n, []).append(np.arange(start, start + len(w)))
            self.keys.append((key, start, len(w), n))
            start += len(w)
        self.G = rows(L)
        self.g = np.concatenate(rhs)
        self.scale = np.concatenate(self.scale)
        self.E = eq.toarray()
        self.lin = np.r_[np.arange(s), np.hstack(self.groups.pop(0))]
        self.indices = []
        for n, S in self.groups.items():
            T = np.array(S)
            x, y = np.tril_indices(n)
            table = np.empty((n, n), dtype=int)
            table[x, y] = table[y, x] = np.arange(len(x))
            weights = np.where(np.eye(n), 1.0, 2**-0.5)
            self.indices.append((T[:, table], T, x, y, weights))
        self.init()

    def init(self):
        G = self.G
        s = G.shape[1]
        m = len(self.E)
        w = 1.0 / np.sqrt(np.asarray(G.power(2).sum(axis=0)).ravel())
        G = (G @ sparse.diags(w)).tocsc()
        self.H = G
        self.w = w
        self.E *= w
        print("G", G.shape, G.nnz, np.min(w), np.max(w), flush=True)
        K = (G.T @ G).toarray(order="F")
        rid = param("RIDGE", "1.e-13")
        K[np.diag_indices(s)] += rid
        self.K = cho_factor(K, lower=True, overwrite_a=True, check_finite=False)
        V = cho_solve(self.K, self.E.T, check_finite=False)
        self.right = cho_solve(
            cho_factor(self.E @ V, check_finite=False), V.T, check_finite=False
        ).T
        print(
            "built",
            round(time.perf_counter() - self.t0, 2),
            "eq",
            np.linalg.norm(self.E @ self.right - np.eye(m)),
            flush=True,
        )

    def cone(self, x):
        z = np.empty_like(x)
        z[self.lin] = np.maximum(x[self.lin], 0.0)
        rank = 0
        for I, T, i, j, w in self.indices:
            A = x[I] * w
            d, P = np.linalg.eigh(A)
            rank += np.sum(d < 0)
            d[d < 0] = 0
            y = (P * d[:, None, :]) @ P.transpose((0, 2, 1))
            z[T] = y[:, i, j] / w[i, j]
        self.rank = rank
        return z

    def proj(self, x):
        g = self.H.T @ (x - self.g)
        u = cho_solve(self.K, g, check_finite=False)
        u += self.right @ (self.test.h - self.E @ u)
        self.p = u * self.w
        return self.H @ u + self.g

    def solve(self, Y=None):
        n = self.test.nvar
        w = self.g.copy()
        w[:n] = self.scale[:n] / self.scale[:n]
        if Y is not None:
            Y = np.maximum(Y, 0.0)
            Y /= sum(Y)
            x = np.r_[*self.test.r.marginal(Y), Y]
            w = self.G @ x + self.g
        relax = param("RELAX", "1.7")
        for i in range(int(param("IT", 500))):
            q = self.proj(w)
            z = self.cone(2 * q - w)
            res = z - q
            if i % int(param("OUT", 50)) == 0:
                v = self.cone(q) - q
                worst = [
                    (k, np.linalg.norm(v[start : start + h] / self.scale[start : start + h]))
                    for k, start, h, _ in self.keys
                ]
                print(
                    "iter",
                    i,
                    round(time.perf_counter() - self.t0, 2),
                    np.linalg.norm(res),
                    np.linalg.norm(v),
                    "rank",
                    self.rank,
                    "min",
                    min(self.p),
                    "max",
                    max(worst, key=lambda x: x[1]),
                    "cos",
                    np.dot(w - q, q),
                    flush=True,
                )
            w += relax * res
        if name := os.getenv("SAVE"):
            np.savez(
                name,
                t=self.test.r.t,
                q=self.p[-self.test.r.kq :],
                N=self.test.N,
                rep=self.test.r.rep,
            )


if __name__ == "__main__":
    m, N, d = map(int, sys.argv[1:4])
    a = Test(Array(grids[m]), N)
    if d >= 0:
        a.anchored(d)
    if os.getenv("EXTRA"):
        apply(a, os.getenv("EXTRA"))
    h = Split(a)
    Y = None
    if len(sys.argv) > 4:
        Y = np.load(sys.argv[4])["q"]
    h.solve(Y)
