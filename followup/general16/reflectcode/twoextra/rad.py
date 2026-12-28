"""One-variable and matrix tests for the one-deletion, two-addition bound."""

from pathlib import Path
import sys, json

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from core import (
    Q,
    N,
    PI,
    fourier,
    ints,
    positive_matrix,
    nonnegative,
    poly,
    fac,
    X,
    basis,
    taper,
    bilinear,
)

TRI = ((0, 0, 0), (1, 1, 1), (0, 1, 1), (0, 2, 2), (0, 3, 3), (1, 3, 3), (2, 3, 3))
PAIR = sorted(
    {(min(i, j), max(i, j), a) for t in TRI for v in range(3) for i, j, a in [t[v:] + t[:v]]}
)


def add(*terms):
    d = len(terms[0][1])
    return [[sum(c * A[i][j] for c, A in terms) for j in range(d)] for i in range(d)]


def axis(u, h):
    E = poly([Q(8**j, fac(j)) for j in range(111)])
    err = Q(24**111, fac(111)) / (1 - Q(24, 112))
    f = u * E - h
    return nonnegative(f, 1, 2) + nonnegative(f + err * u, 1, 2)


class Code:
    def __init__(self, file):
        c = json.loads(Path(file).read_text())
        self.h = h = c["h"]
        self.k = k = c["k"]
        self.p = p = c["p"]
        self.d = d = c["d"]
        self.scale = c["scale"]
        ints([h, k, p, d, self.scale])
        assert h in (8, 16) and self.scale > 0 and 2 <= k <= 10 and 1 <= p <= 10 and 1 <= d <= 75
        self.t = Q(1, 6) if h == 8 else Q(0)
        self.G, self.P, self.W, self.T = (c[x] for x in ("G", "P", "W", "T"))
        assert all(len(m) == p + 1 for m in (self.G, self.P, self.W, self.T))
        z = c["z"]
        assert len(z) == 4 and all(len(row) == d + 1 for row in z)
        f = [fourier(w) for w in z]
        self.F = tuple(v[0] for v in f)
        self.H = tuple((2 * N * v(16 * X)).reduce() for v in self.F)
        self.Q = tuple(v[1] for v in f)
        self.A = [[row[-4 * k :] for row in g[-4 * k :]] for g in self.G]

    def mat(self, i, j, l):
        k = self.k
        return [r[k * j : k * (j + 1)] for r in self.A[l][i * k : k * (i + 1)]]

    def matrix(self, i, j, a, l):
        t = self.t
        G = self.mat(i, j, l)
        P, W, T = self.P[l], self.W[l], self.T[l]
        if i == j == 1:
            assert a in (0, 1)
            return add((1, G), (1 if a == 0 else -t, P))
        if i == j == 3:
            if a == 0:
                return add((2, G), (1 - t, W), (1 + t, T))
            if a == 1:
                return add((2, G), (-2 * t, W))
            assert a == 2
            return add((1 + t, W), (-1 - t, T))
        if {i, j} == {1, 3}:
            return add((1 + t, G))
        return G

    def block(self, u):
        assert (min(u[0], u[1]), max(u[0], u[1]), u[2]) in PAIR
        return [self.matrix(*u, l) for l in range(self.p + 1)]

    def share(self, i, j, a):
        if not i or not j:
            return Q(1)
        if a == 0:
            return Q(1, 2)
        if a == 1:
            return Q(1, 2) if i == 1 else Q(1, 4)
        if a == 2:
            return Q(1, 7) if self.h == 8 else Q(0)
        assert a == 3
        return Q(9, 20) if min(i, j) == 1 else Q(1, 10)

    def matrices(self):
        for l, g in enumerate(self.G):
            assert len(g) == 4 * self.k + int(l == 0)
            positive_matrix(g)
            assert all(x == 0 for r in self.mat(1, 2, l) for x in r)
            P, W, T = self.P[l], self.W[l], self.T[l]
            for a in P, W, T:
                assert len(a) == self.k
                positive_matrix(a)
            D = self.mat(1, 3, l)
            Y = [x + [-z for z in y] for x, y in zip(P, D)]
            Y += [[-z for z in y] + x for x, y in zip(W, zip(*D))]
            positive_matrix(Y)
            if self.h == 8:
                positive_matrix(add((6, self.mat(3, 3, l)), (1, T), (-1, W)))

    def fourier(self):
        u, v, w, q = self.Q
        n = self.h - 1
        L = [
            u + r * v + sign * w + r * s * q
            for r in (n, -1)
            for sign, s in ((-1, 0), (1, -2), (1, 2))
        ]
        if self.h == 16:
            L.extend([v - 2 * q, v + 2 * q])
        counts = [nonnegative(x) for x in L] + [nonnegative(-x, 32) for x in self.F]
        print("Rays", counts)

    def volume(self):
        u, v, w, q = (g(0) for g in self.Q)
        n = self.h - 1
        T = (u + n * v + w + 2 * n * q) / (n + 2)
        if self.h == 16:
            T = min(T, v + 2 * q)
        cost = self.F[0](0) + Q(self.G[0][0][0], 2 * N)
        assert cost > 0 and T > 0
        vol = (PI / 2) ** 8 * T / cost
        print("Volume per site greater than", int(vol * 10**10), "times 10^-10", flush=True)
        assert vol > 16

    def short(self):
        k = self.k
        v = [taper(X) * t for t in basis(X, k)]
        for i in range(4):
            D = sum(bilinear(g, v, v) for g in self.block((i, i, 0))) / 2
            D += sum(a * t for a, t in zip(self.G[0][0][1 + k * i : 1 + k * (i + 1)], v))
            print("Short", i, axis(-D, self.H[i]))

    def check(self):
        self.matrices()
        self.volume()
        self.fourier()
        self.short()


if __name__ == "__main__":
    Code(sys.argv[1]).check()
