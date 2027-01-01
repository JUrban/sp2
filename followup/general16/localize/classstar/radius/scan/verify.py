"""Verify the common obstruction to calibrated three-shell tests.
Doubled coordinates. The only input file required is solution.txt.
"""

from pathlib import Path
from fractions import Fraction as Q
from math import lcm
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, breadth_first_order
from flint import fmpz_mat

if not __debug__:
    raise RuntimeError("Enable assertions")


def grid(h2):
    # The odd-coordinate pattern is affine on F_2^4.
    # Enumerate on each such pattern by the remaining squared norm.
    def gen(H):
        w = [0] * 16

        def rec(i, left, s):
            if i == 16:
                if left == 0 and s % 4 == 0:
                    yield tuple(w)
                return
            for z in range(-4 + H[i], 5, 2):
                if z * z <= left:
                    w[i] = z
                    yield from rec(i + 1, left - z * z, s + z)

        yield from rec(0, 4 * h2, 0)

    for h in range(16):
        for a in range(2):
            yield from gen([((j & h).bit_count() + a) % 2 for j in range(16)])


def label(Z):
    slope = ((Z[:, [1, 2, 4, 8]] ^ Z[:, 0, None]) % 2) @ np.array([1, 2, 4, 8])
    syndrome = np.bitwise_xor.reduce((Z // 2 % 2) * np.arange(16), axis=1)
    return 16 * slope + syndrome


def domain():
    D = np.array(list(grid(4)), dtype=np.int16)
    L = label(D)
    U = np.array(list(grid(2)), dtype=np.int16)
    Y = np.array(list(grid(3)), dtype=np.int16)
    n = [4320, 518400, 4320, 61440]
    sets = [D[L == 0], D[L != 0], U, Y]
    assert [len(v) for v in sets] == n
    return np.vstack(sets), np.repeat(np.arange(4, dtype=np.int16), n), n


class Witness:
    def __init__(self):
        self.z, self.level, self.n = domain()
        self.N = len(self.z)
        self.code = 9 ** np.arange(16, dtype=np.int64)
        h = self.z @ self.code
        self.order = np.argsort(h)
        self.keys = h[self.order]
        assert np.all(np.diff(self.keys) > 0)
        data = iter(map(int, (Path(__file__).parent / "solution.txt").read_text().split()))
        self.D = next(data)
        self.d = [0, next(data), next(data), next(data)]
        assert self.D > 0 and self.d == [0, 2280, 19, 382]

        def ints(n):
            return [next(data) for _ in range(n)]

        def gen():
            g = ints(5 * 256)
            assert all(-4 <= x <= 4 for x in g)
            return np.array(g, dtype=np.int16).reshape(5, 16, 16)

        def site():
            v = ints(16)
            assert all(-4 <= x <= 4 for x in v)
            return int(self.lookup(np.array([v], np.int16))[0])

        self.G = gen()
        self.base = [None]
        self.H = [None]
        self.a = []
        self.rep = []
        self.T = []
        for a in range(1, 4):
            self.base.append(site())
            assert self.level[self.base[a]] == a
            self.H.append(gen())
            for j in range(next(data)):
                self.a.append(a)
                self.rep.append(site())
                self.T.append(Q(next(data), self.D))
        self.R = len(self.a)
        self.b = list(map(int, self.level[self.rep]))
        self.dist = []
        for j in range(next(data)):
            k, m, n, x, y = ints(5)
            assert (
                (m == 0 and 0 <= k <= 8 and 0 <= n <= 16)
                or (m == 1 and k == 0 and 0 <= n <= 8)
                or (m == 1 and n == 0 and 0 <= k <= 4)
                or (m, k, n) == (2, 0, 0)
            )
            assert x >= 0 and y > 0
            self.dist.append(([0, k, m, n], Q(x, y)))
        assert next(data, None) is None
        print("Sites", self.n, "ordered cells", self.R, flush=True)

    def lookup(self, X):
        pos = self.order[np.searchsorted(self.keys, X @ self.code)]
        assert np.array_equal(self.z[pos], X)
        return pos

    def graph(self, gens, base=None):
        images = []
        for g in gens:
            assert np.array_equal(g @ g.T, 16 * np.eye(16, dtype=np.int16))
            W = self.z @ g
            assert np.all(W % 4 == 0)
            p = self.lookup(W // 4).astype(np.int32)
            assert np.array_equal(self.level[p], self.level)
            if base is not None:
                assert p[base] == base
            images.append(p)
        M = np.stack(images, axis=1)
        gr = csr_matrix(
            (np.ones(M.size, dtype=np.int8), M.ravel(), np.arange(self.N + 1) * len(gens)),
            shape=(self.N, self.N),
        )
        return M, gr

    def partition(self):
        M, gr = self.graph(self.G)
        assert connected_components(gr, connection="strong", return_labels=False) == 4
        self.moves = M
        self.pred = [None]
        self.cl = [None]
        self.orbs = [None]
        self.s = [0] * self.R
        for a in range(1, 4):
            nodes, tree = breadth_first_order(gr, self.base[a])
            assert len(nodes) == self.n[a]
            self.pred.append(tree)
            _, g = self.graph(self.H[a], self.base[a])
            L, lab = connected_components(g, directed=False)
            ix = [r for r in range(self.R) if self.a[r] == a]
            q = np.full(L, -1, dtype=np.int32)
            q[lab[np.array(self.rep)[ix]]] = ix
            assert len(ix) == L and (q >= 0).all()
            c = q[lab]
            self.cl.append(c)
            self.orbs.append(ix)
            cnt = np.bincount(c)
            for r in ix:
                self.s[r] = int(cnt[r])
            print("Orbit", a, "cells", L, "sizes sum", sum(self.s[r] for r in ix), flush=True)

    def transport(self, r):
        # Return the cell of (rep[r],z) for each z, using a word in the generators.
        a = self.b[r]
        u = self.rep[r]
        walk = []
        while u != self.base[a]:
            t = self.pred[a][u]
            assert t >= 0
            j = np.flatnonzero(self.moves[t] == u)[0]
            walk.append(j)
            u = t
        val = self.cl[a]
        for j in reversed(walk):
            # z -> g^{-1} z, hence new[g z]=old[z].
            w = np.empty_like(val)
            w[self.moves[:, j]] = val
            val = w
        return val

    def pairs(self):
        U = self.z[self.level == 2]

        def signature(x, y):
            h = (U @ x + 16) * 33 + (U @ y + 16)
            return (int(x @ y), np.bincount(h, minlength=1089).tobytes())

        keys = {}
        self.sq = []
        self.pr = [Q(x, y) for x, y in zip(self.d, self.n)]
        self.p = []
        self.C = []
        for r, (a, b, t) in enumerate(zip(self.a, self.b, self.T)):
            v = self.base[a]
            u = self.rep[r]
            x, y = self.z[v], self.z[u]
            keys[a, b, signature(x, y)] = r
            g = int((x - y) @ (x - y))
            assert g % 4 == 0
            self.sq.append(g // 4)
            p = t / (self.n[a] * self.s[r])
            self.p.append(p)
            self.C.append(p - self.pr[a] * self.pr[b])
            assert 0 <= p <= min(self.pr[a], self.pr[b])
            if g == 0:
                assert p == self.pr[a]
            if 0 < g < 16:
                assert p == 0
        assert len(keys) == self.R
        for r, (a, b, t) in enumerate(zip(self.a, self.b, self.T)):
            if b == 0:
                continue
            u = self.z[self.base[a]]
            v = self.z[self.rep[r]]
            j = keys[b, a, signature(v, u)]
            assert self.p[r] == self.p[j]
        for a in range(1, 4):
            for b in range(4):
                assert (
                    sum(self.T[r] for r in self.orbs[a] if self.b[r] == b) == self.d[a] * self.d[b]
                )
        print("Distinct invariant signatures, symmetry, totals, marginals and conflicts verified")

    def cap_stats(self):
        P = self.z[self.level == 0]

        def incident(z, a):
            return P @ z == (12 if a == 1 else 8)

        w = [0, 8, 30, 135]
        F = [[Q(0) for _ in range(4)] for _ in range(4)]
        lens = Q(0)
        for r, (a, b, t) in enumerate(zip(self.a, self.b, self.T)):
            if b == 0:
                continue
            u = incident(self.z[self.base[a]], a)
            v = incident(self.z[self.rep[r]], b)
            assert int(u.sum()) == w[a] and int(v.sum()) == w[b]
            term = t * int((u & v).sum())
            F[a][b] += term
            if a == 3 and b == 1 and self.sq[r] == 4:
                lens += term
        assert lens <= 1074 * self.d[3]
        assert sum(t for x, t in self.dist) == 4320
        for a in range(1, 4):
            assert sum(t * x[a] for x, t in self.dist) == w[a] * self.d[a]
            for b in range(1, 4):
                assert sum(t * x[a] * x[b] for x, t in self.dist) == F[a][b]
        print("Joint first and second moments, common contacts per outer mark", lens / self.d[3])
        # Every marked cap, conditioned on an individual selected point.
        num = 0
        for r in range(self.R):
            if self.b[r] != 0:
                continue
            a = self.a[r]
            h = self.z[self.rep[r]]
            dots = self.z @ h
            deg = []
            v = [Q(0) for _ in range(16)]
            for j in range(1, 4):
                ix = np.flatnonzero((self.level == j) & (dots == (12 if j == 1 else 8)))
                assert len(ix) == [0, 960, 30, 1920][j]
                c = self.cl[a][ix]
                d = np.bincount(c, minlength=self.R)
                deg.append(sum(int(d[l]) * self.p[l] for l in self.orbs[a]) / self.pr[a])
                if j == 1:
                    for l, u in zip(c, self.z[ix] * 4 - 3 * h):
                        for m, s in enumerate(u):
                            v[m] += self.p[l] * int(s)
            k, m, n = deg
            assert k + 4 * m <= 8 and 8 * m + n <= 16
            assert sum(x * x for x in v) <= 112 * (8 - k) ** 2 * self.pr[a] ** 2
            num += 1
        print("Conditional cap cases", num)

    def psd(self):
        D = lcm(*(q.denominator for q in self.C))
        C = np.array([int(D * q) for q in self.C], dtype=object)
        for a in range(1, 4):
            L = [r for r in self.orbs[a] if self.b[r] > 0]
            I = np.array(L)
            mat = []
            for r in L:
                c = self.transport(r)
                g = np.bincount(self.cl[a] * self.R + c, minlength=self.R**2).reshape(
                    self.R, self.R
                )
                mat.append((g[I].astype(object) @ C) * self.s[r])
            M = np.array(mat, dtype=object)
            assert np.array_equal(M, M.T)
            K = []
            for b in range(1, 4):
                j = np.flatnonzero(np.array(self.b)[I] == b)
                assert np.all(M[:, j].sum(axis=1) == 0)
                K.extend(j[1:])
            A = fmpz_mat(M[np.ix_(K, K)].tolist())
            # Real eigenvalues. det(t I+A) must have positive coefficients.
            f = (-A).charpoly()
            assert len(f) == len(K) + 1 and all(x > 0 for x in f)
            print(
                "Orbit",
                a,
                "dimension",
                len(I),
                "known null vectors",
                3,
                "positive complementary rank",
                len(K),
                flush=True,
            )

    def verify(self):
        self.partition()
        self.pairs()
        self.cap_stats()
        self.psd()
        _, d, m, n = self.d
        assert d == 120 * m and m <= 32 and n <= 512
        assert d + 15 * m + Q(n, 40) <= 4320
        score = 135 * m + Q(135 * n, 16)
        assert score == Q(46305, 8)
        print("PASS. Simultaneous score", score, "ratio", score / 4320)


if __name__ == "__main__":
    Witness().verify()
