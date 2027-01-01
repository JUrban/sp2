"""Exact angular polynomials. q_i labels a closed interval with its own pricing rule."""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement
import json

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

zones = [(-4, Q(-19, 5)), (Q(-19, 5), -3), (-2, -1), (0, 1), (2, 2)]
bw = [(0, -4), (2, -2), (2, -1), (3, 0), (3, 1), (4, 2)]
counts = [1, 280, 1024, 1710, 1024, 280]
orders = [1, 2, 3, 4, 5, 6, 7, 9]
cost = (6, 1, 0, 0, 0)
a = Q(419, 5000)


def j(t):
    return t * (t * t - 1) * (t * t - 4)


def F(t, k):
    return j(t) * (t + (t * t - Q(103, 13)) * k)


def b(t):
    return ((2 + Q(t, 2)) ** 2 / 15 + (1 - Q(t, 2)) * (2 - Q(t, 2))) / 2


def bet(t):
    return Q(13, 500) * t * t * (1 - t)


@cache
def cheb(t, d):
    L = [1, t]
    for k in range(2, d + 1):
        L.append(2 * t * L[-1] - L[-2])
    return L[: d + 1]


@cache
def v(B, d, h, t):
    # Three Chebyshev blocks and one coordinate for the isolated value, except in degrees four and five.
    z, l, w = B
    if d in (4, 5) and h == 4:
        s = [-1, 4, -6, 4] if d == 4 else [1, -2, 0, 2]
        return tuple(
            sum(a * b for a, b in zip(s, col)) for col in zip(*(v(B, d, *x) for x in bw[1:5]))
        )
    r = []
    for use, p, k in [(h < 2, 2 * t + 7, l), (h == 2, 2 * t + 3, w), (h == 3, 2 * t - 1, z)]:
        r.extend(cheb(p, k) if use else [0] * (k + 1))
    if d < 4:
        r.append(int(h == 4))
    return tuple(r)


@cache
def center(B):
    return tuple(sum(a * b for a, b in zip(counts, col)) for col in zip(*(v(B, 0, *x) for x in bw)))


def basis_product(u, w):
    return [
        u[i] * w[k] + (w[i] * u[k] if k != i else 0)
        for i, k in combinations_with_replacement(range(len(u)), 2)
    ]


def dot(r, s):
    assert len(r) == len(s)
    return sum(a * b for a, b in zip(r, s))


@cache
def zonal(n, x, y, D):
    # y^(d/2) P_d^n(x / sqrt(y)), interpreted as a polynomial.
    H = [1, x]
    for k in range(1, D):
        H.append(Q((2 * k + n - 2) * x * H[-1] - k * y * H[-2], k + n - 2))
    return H[: D + 1]


def gram(x, y, z):
    return 64 - 4 * (x * x + y * y + z * z) + 2 * x * y * z


def axis(B, h, x):
    # Pair-side coefficients in the bound. The fixed term is 1 minus the positive chord price.
    H = zonal(16, Q(x, 4), 1, max(orders))
    r = [H[k] for k in orders]
    r.extend(-F(x, pa) / F(-4, pa) if h < 2 else 0 for pa in [0, a])
    r.extend((6 - cost[h]) * c for c in v(B, 0, h, x))
    for d in range(6):
        w = v(B, d, h, x)
        if d == 0:
            s = tuple(i - 2 * k for i, k in zip(w, center(B)))
            r.extend(basis_product(w, s))
        else:
            r.extend(f * (1 - Q(x * x, 16)) ** d for f in basis_product(w, w))
    return r


@cache
def projection(x, y, z):
    return zonal(15, Q(4 * z - x * y, 16), Q((16 - x * x) * (16 - y * y), 256), 5)


def equality(B, T):
    # Sum on a triangle, over the three choices of marked direction.
    r = [0] * len(axis(B, *bw[0]))
    for (i, x), (j, y), (k, z) in cycles(T):
        row = [0] * 10
        row.extend(-Q(cost[i] * b + cost[j] * a, 2) for a, b in zip(v(B, 0, i, x), v(B, 0, j, y)))
        for d, p in enumerate(projection(x, y, z)):
            row.extend(p * e for e in basis_product(v(B, d, i, x), v(B, d, j, y)))
        assert len(row) == len(r)
        r = [p + q for p, q in zip(r, row)]
    return r


def cycles(T):
    x, y, z = T
    return ((x, y, z), (y, z, x), (z, x, y))


def equations(B):
    for p in bw:
        yield axis(B, *p) + [1]
    for T in combinations_with_replacement(bw, 3):
        if gram(*(s for k, s in T)) >= 0:
            yield equality(B, T) + [0]


def spd(A):
    # Fraction-free positive pivots.
    A = [list(row) for row in A]
    denom = 1
    while A:
        k = A[0][0]
        assert k > 0
        T = []
        for i in range(1, len(A)):
            L = []
            for j in range(1, len(A)):
                u = A[i][j] * k - A[i][0] * A[0][j]
                q, r = divmod(u, denom)
                assert not r
                L.append(q)
            T.append(L)
        denom = k
        A = T


class Formula:
    def __init__(self, B, D, coeff):
        self.B = tuple(B)
        self.D = D
        self.coeff = coeff
        assert len(B) == 3 and min(B) >= 2 and D > 0
        assert len(coeff) == len(axis(self.B, *bw[0]))
        assert min(coeff[:10]) >= 0
        self.count = len(v(self.B, 0, *bw[0]))
        self.c = coeff[10 : 10 + self.count]
        j = 10 + self.count
        self.blocks = []
        for d in range(6):
            n = len(v(self.B, d, *bw[0]))
            A = [[0] * n for _ in range(n)]
            for k, l in combinations_with_replacement(range(n), 2):
                A[k][l] = A[l][k] = coeff[j]
                j += 1
            spd(A)
            self.blocks.append(A)
        assert j == len(coeff)
        M = center(self.B)
        assert sum(coeff[:10]) + dot(M, [dot(row, M) for row in self.blocks[0]]) == 4319 * D
        for eq in equations(self.B):
            assert dot(eq, coeff + [D]) == 0

    @cache
    def mark(self, i, x):
        return dot(self.c, v(self.B, 0, i, x))

    @cache
    def entry(self, i, x, j, y):
        return tuple(
            dot([dot(row, v(self.B, d, i, x)) for row in A], v(self.B, d, j, y))
            for d, A in enumerate(self.blocks)
        )

    def pair(self, i, x):
        return self.D + dot(axis(self.B, i, x), self.coeff)

    def triple(self, T):
        r = 0
        for (i, x), (j, y), (k, z) in cycles(T):
            r += dot(self.entry(i, x, j, y), projection(x, y, z))
            r -= Q(cost[i] * self.mark(j, y) + cost[j] * self.mark(i, x), 2)
            if i == 4 and j == 4 and k == 3:
                r += self.D * bet(z)
        return r


def read(path):
    with open(path) as src:
        data = json.load(src)
    return Formula(data["degrees"], data["scale"], data["numerators"])
