"""Exact integer witness and univariate inequalities."""

import sys, json
from pathlib import Path
from math import comb, factorial as fac
from functools import lru_cache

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
    X,
    basis,
    bilinear,
    upper_series,
)


class Code:
    def __init__(self, file):
        c = json.loads(Path(file).read_text())
        self.k = k = c["k"]
        self.m = m = c["m"]
        self.p = p = c["p"]
        self.d = d = c["d"]
        self.S = S = c["scale"]
        ints([k, m, p, d, S])
        assert 2 <= k <= 14 and 2 <= m <= 10 and 1 <= p <= 10 and 1 <= d <= 75 and S > 0
        self.G = c["G"]
        assert len(self.G) == p + 1 and len(c["z"]) == d + 1
        self.A = [[row[-k - m :] for row in g[-k - m :]] for g in self.G]
        self.C = [self.G[0][0][1 : 1 + k], self.G[0][0][1 + k :]]
        self.F, self.Q = fourier(c["z"])
        self.H = (2 * N * self.F(20 * X)).reduce()

    def block(self, i, j, l):
        k, m = self.k, self.m
        a = [slice(0, k), slice(k, k + m)]
        return [r[a[j]] for r in self.A[l][a[i]]]

    def basic(self):
        for l, g in enumerate(self.G):
            assert len(g) == self.k + self.m + int(l == 0)
            positive_matrix(g)
        cost = self.F(0) + Q(self.G[0][0][0], 2 * N)
        assert cost > 0 and self.Q(0) > 0
        vol = (2 * PI / 5) ** 8 * self.Q(0) / cost
        print("Lower bound on covolume times 10^10", int(vol * 10**10), flush=True)
        print("Rays", nonnegative(self.Q), nonnegative(-self.F, 30), flush=True)
        return vol

    def feat(self, x, t):
        y = (x - 1) * 2 + 1 if t else (4 * x - 1) / 3 + 1
        v = (1 - Q(4, 5) * (x - 1)) ** 4 if t else (1 - (x - Q(1, 4)) / 2) ** 8
        return [u * v for u in basis(y, self.m if t else self.k)]

    def one(self, x, i):
        v = self.feat(x, i)
        return (
            sum(a * b for a, b in zip(self.C[i], v))
            + sum(bilinear(self.block(i, i, j), v, v) for j in range(self.p + 1)) / 2
        )

    def diag(self):
        for i, (l, h) in enumerate(((1, Q(3, 2)), (Q(1, 4), Q(3, 8)), (Q(3, 8), 1))):
            U = self.one(X, int(i == 0))
            U += self.cheb(l, h)(X)
            if i:
                if i == 1:
                    v = self.feat(X, 0)
                    w = self.feat(4 * X, 1)
                    U += sum(
                        bilinear(self.block(0, 1, j), v, w) for j in range(self.p + 1)
                    ) + self.one(4 * X, 1)
                U += self.cheb(4 * l, 4 * h)(4 * X)
            print("Diagonal", i, nonnegative(-U.reduce(), l, h), flush=True)

    @lru_cache(None)
    def cheb(self, l, h):
        """Polynomial upper bound on H(s)*exp(-10s) for l<=s<=h.
        Absolute Taylor tail bounds followed by an exact Chebyshev conversion."""
        v = Q(h - l, 2)
        m = Q(h + l, 2)
        P = self.H(m + v * X)
        norm = sum(abs(x) for x in P.coeffs())
        a, b = upper_series(10 * m, 205)
        c, e = upper_series(10 * v, 142)
        err = norm * ((1 / a - 1 / b) * e + (e - c) / a)
        W = (P * poly([(-10 * v) ** j / fac(j) for j in range(142)])).coeffs()
        # Work in the integer file scale and charge one unit per truncation.
        w = [int(x / a) for x in W]
        err += len(w)
        # x^j = sum_m 2^-j binom(j,m) T_|j-2m|(x).
        n = len(w) - 1
        coeff = [0] * (n + 1)
        for j, u in enumerate(w):
            t = u << (n - j)
            for k in range(j + 1):
                coeff[abs(j - 2 * k)] += t * comb(j, k)
        H = 1 << n
        while len(coeff) > 1 and abs(coeff[-1]) <= H * Q(self.S, 10**11 * len(w)):
            err += Q(abs(coeff.pop()), H)
        q = [int(Q(t, H)) for t in coeff]
        err += len(q)
        q[0] += int(err) + 1
        assert err < Q(self.S, 10**10)
        r = basis(1 + X / 2 + Q(1, 2), len(q))[: len(q)]
        ans = sum(y * z for y, z in zip(q, r))
        return ans((X - m) / v).reduce()


if __name__ == "__main__":
    q = Code(sys.argv[1])
    q.basic()
    q.diag()
