"""Integer and rational checks for the five-translate criterion.
The polynomial helpers come from the single lattice verifier in this project.
Run with standard Python, with assertions enabled.
"""

from fractions import Fraction as Q
from math import comb, factorial as fac, lcm, gcd
from pathlib import Path
import json
from count import count

if not __debug__:
    raise RuntimeError("Enable assertions")


def ints(v):
    assert all(type(a) is int for a in v)


def atan(q, n):
    return sum(Q((-1) ** i, (2 * i + 1) * q ** (2 * i + 1)) for i in range(n))


PI = Q("3.141592653589793")
EPS = Q(1, 10**15)
assert PI < 16 * atan(5, 14) - 4 * atan(239, 5) < 16 * atan(5, 15) - 4 * atan(239, 4) < PI + EPS

# Three-variable polynomials with integer coefficients over a common denominator.
zero = (0, 0, 0)


class Poly:
    def __init__(self, a, b=1):
        assert type(b) is int and b > 0
        self.a = a
        self.b = b

    def __add__(self, q):
        if not isinstance(q, Poly):
            q = constant(q)
        d = lcm(self.b, q.b)
        l = d // self.b
        r = d // q.b
        a = self.a.copy() if l == 1 else {k: v * l for k, v in self.a.items()}
        for k, v in q.a.items():
            a[k] = a.get(k, 0) + v * r
        return Poly(a, d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.a.items()}, self.b)

    def __sub__(self, q):
        return self + (-q)

    def __rsub__(self, q):
        return q + (-self)

    def __mul__(self, q):
        if not isinstance(q, Poly):
            assert isinstance(q, (int, Q))
            return Poly({k: v * q.numerator for k, v in self.a.items()}, self.b * q.denominator)
        a = {}
        for (i, j, k), v in self.a.items():
            if v:
                for (u, w, t), c in q.a.items():
                    pos = (i + u, j + w, k + t)
                    a[pos] = a.get(pos, 0) + v * c
        return Poly(a, self.b * q.b)

    __rmul__ = __mul__

    def __truediv__(self, q):
        return self * Q(1, q)

    def __pow__(self, n):
        assert type(n) is int and n >= 0
        p = constant(1)
        for i in range(n):
            p = p * self
        return p

    def at(self, i, j=0, k=0):
        return Q(self.a.get((i, j, k), 0), self.b)

    def coeffs(self):
        assert all(j == k == 0 for (i, j, k) in self.a)
        return [self.at(i) for i in range(1 + max((i for i, j, k in self.a), default=0))]

    def __call__(self, t):
        out = 0
        for c in reversed(self.coeffs()):
            out = out * t + c
        return out

    def reduce(self):
        g = gcd(self.b, *self.a.values())
        return Poly({k: v // g for k, v in self.a.items() if v}, self.b // g)

    def permute(self, i, j, k):
        return Poly({(key[i], key[j], key[k]): v for key, v in self.a.items()}, self.b)


def constant(q):
    assert isinstance(q, (Q, int))
    return Poly({zero: q.numerator}, q.denominator)


def poly(v):
    d = lcm(*(c.denominator for c in v))
    return Poly({(i, 0, 0): c.numerator * (d // c.denominator) for i, c in enumerate(v)}, d)


X, Y, Z = [Poly({pos: 1}) for pos in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]]


def nonnegative(p, l=0, h=None):
    """Descartes test. For a finite interval substitute (l+h*t)/(1+t).
    On the ray substitute l+32*t. Clear denominators. Recursively split
    the nonnegative ray at one, reversing the coefficients on [0,1]."""
    c = p.coeffs()
    n = len(c) - 1
    d = lcm(*(t.denominator for t in c))
    a = [t.numerator * (d // t.denominator) for t in c]
    m = lcm(l.denominator, h.denominator if h is not None else 1)
    u = int(l * m)
    v = 32 * m if h is None else int((h - l) * m)
    b = [
        sum(a[j] * comb(j, i) * u ** (j - i) * m ** (n - j) for j in range(i, n + 1)) * v**i
        for i in range(n + 1)
    ]
    if h is not None:
        b = [sum(b[j] * comb(n - j, i - j) for j in range(i + 1)) for i in range(n + 1)]

    def plus_one(t):
        return [sum(t[j] * comb(j, i) for j in range(i, n + 1)) for i in range(n + 1)]

    def go(t, depth):
        if min(t) >= 0:
            return 1
        assert t[0] >= 0 and t[-1] >= 0 and depth < 180, ("sign", l, h, depth)
        return go(plus_one(t), depth + 1) + go(plus_one(t[::-1]), depth + 1)

    return go(b, 0)


def fourier(z):
    """Laguerre recurrence. Each list uses a common positive scale."""
    ints(z)
    p = constant(1)
    q = constant(0)
    a = b = constant(0)
    for i, c in enumerate(z):
        a += c * p
        b += (-1) ** i * c * p
        p, q = (((2 * i + 8 - X) * p - i * q) / (8 + i)).reduce(), p
    return a.reduce(), b.reduce()


def zonal(j):
    # Coefficient definition of C_j^7(t)/C_j^7(1).
    return sum(
        Q(
            (-1) ** i * fac(j + 6 - i) * 2 ** (j - 2 * i),
            fac(6) * fac(i) * fac(j - 2 * i) * comb(j + 13, j),
        )
        * X ** (j - 2 * i)
        for i in range(j // 2 + 1)
    )


N = 65535


def positive_matrix(M):
    assert [list(c) for c in zip(*M)] == M
    for v in M:
        ints(v)
    # Symmetric elimination over the rationals.
    while M:
        d = M[0][0]
        assert d > 0
        M = [[p - Q(r[0] * t, d) for p, t in zip(r[1:], M[0][1:])] for r in M[1:]]


def bilinear(M, v, w):
    return sum(a * sum(t * b for b, t in zip(w, r)) for a, r in zip(v, M))


def upper_series(x, n):
    s = sum(x**j / fac(j) for j in range(n))
    assert 0 <= x < n + 1 and isinstance(x, Q)
    return s, s + x**n / fac(n) / (1 - x / (n + 1))


def basis(t, k):
    x = 2 * t - 3
    a = [constant(1), x]
    for _ in range(k - 2):
        a.append(2 * x * a[-1] - a[-2])
    return a[:k]


def taper(t):
    return (2 - t) * (1 - Q(11, 20) * (t - 1)) ** 4


class Data:
    def __init__(self, file):
        c = json.loads(Path(file).read_text())
        self.k = k = c["k"]
        self.p = p = c["p"]
        self.d = d = c["d"]
        self.scale = scale = c["scale"]
        self.eta = eta = c["eta"]
        self.q = q = Q(c["q"])
        self.L = 3 - q
        self.B = B = Q(c["B"])
        self.cap = cap = c["cap"]
        self.b = b = c["b"]
        self.G = G = c["G"]
        self.W = W = c["W"]
        self.z = z = c["z"]
        ints([k, p, d, scale, eta, cap])
        ints(b)
        assert (
            2 <= k <= 15
            and 1 <= p <= 15
            and 3 <= d <= 100
            and scale > 0
            and eta >= 0
            and len(b) == 2
            and min(b) >= 0
        )
        assert len(G) == len(W) == p + 1 and len(z) == 2 and len(z[0]) == len(z[1]) == d + 1
        assert B < 3 and B - self.L >= Q(1, 40)
        self.A = [[row[-2 * k :] for row in g[-2 * k :]] for g in G]
        f = [fourier(w) for w in z]
        self.P = tuple(v[0] for v in f)
        self.H = tuple((2 * N * v(16 * X)).reduce() for v in self.P)
        self.Q = tuple(v[1] for v in f)

    def block(self, i):
        # 00, equal labels, incident labels, 0A
        k = self.k
        if i == 0:
            return [[r[:k] for r in g[:k]] for g in self.A]
        if i == 3:
            return [[r[k:] for r in g[:k]] for g in self.A]
        a, b = (Q(5, 2), 1) if i == 1 else (Q(5, 4), -Q(1, 6))
        return [
            [[a * x + b * y for x, y in zip(r[k:], w)] for r, w in zip(g[k:], W)]
            for g, W in zip(self.A, self.W)
        ]

    def check(self):
        k = self.k
        bounds = count(self.q, self.B)
        assert self.cap >= bounds[-1]
        print("Collision cap", self.cap, "from", bounds)
        for i, (g, w) in enumerate(zip(self.G, self.W)):
            assert len(g) == 2 * k + (i == 0) and len(w) == k
            positive_matrix(g)
            positive_matrix(w)
        T = self.Q[0] + 10 * self.Q[1]
        z = (
            self.P[0](0)
            + Q(self.G[0][0][0], 2 * N)
            + Q(4096 * (self.b[0] + 10 * self.b[1]) + 3 * self.eta * self.cap, N)
        )
        assert T(0) > 0 and z > 0
        vol = (PI / 2) ** 8 * T(0) / (5 * z)
        print("Blocks passed. Lower volume exceeds", Q(int(vol * 10**10), 10**10), flush=True)
        assert vol > Q(160315294609, 10**10)

        def ray(h, l=0):
            return nonnegative(h, l)

        print(
            "Rays", ray(T), ray(self.Q[0] - 2 * self.Q[1]), ray(-self.P[0], 32), ray(-self.P[1], 32)
        )

        def rad(u, h, l, r):
            E = poly([Q(8**j, fac(j)) for j in range(111)])
            err = Q(24**111, fac(111)) / (1 - Q(24, 112))
            assert 0 < l < r < 3
            f = u * E - h
            return nonnegative(f, l, r) + nonnegative(f + err * u, l, r)

        v = [taper(X) * t for t in basis(X, k)]
        for i in [0, 1]:
            D = sum(bilinear(g, v, v) for g in self.block(i)) / 2
            D += sum(a * t for a, t in zip(self.G[0][0][1 + k * i : 1 + k * (i + 1)], v))
            print("Diagonal", i, rad(Q(self.b[i], 2 + 2 * i) - D, self.H[i], 1, 2))
        print("Band", rad(constant(-6 * self.eta), self.H[1], self.L, self.B))


if __name__ == "__main__":
    import sys

    Data(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name("five.json")).check()
