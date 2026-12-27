"""Exact verifier for cyclic/argument.md. Uses Python integers, FLINT and NumPy."""

import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from partner_check import (
    Q,
    Poly,
    N,
    X,
    A,
    x,
    y,
    u,
    fac,
    comb,
    require,
    fmpq_mat,
    cheb,
    bilinear,
    radial,
    ray,
    interval,
    angles,
    bernstein,
    split,
    cells,
)


def profile(t, c):
    return sum(
        comb(len(c) - 1, j) * a * t**j * (1 - t) ** (len(c) - 1 - j) for j, a in enumerate(c)
    )


class Test:
    def __init__(self, obj):
        z, G = obj["z"], obj["G"]
        self.G = G
        self.C, self.w0, self.h, *self.c = obj["b"]
        self.scale = obj["scale"]
        self.tau = tau = Q(obj["tau"])
        self.tail = obj["tail"]
        self.e = obj["taper"]
        require(0 < tau < Q(1, 2))
        require(all(type(v) == int for v in z + obj["b"] + [self.scale, self.tail, self.e]))
        require(
            min(self.C, self.h, self.w0, self.scale, self.tail) > 0 and min(*self.c, self.e) >= 0
        )
        k = self.k = len(G[0]) - 1
        self.p = len(G) - 1
        require(k >= 1 and self.p >= 1)
        for i, block in enumerate(G):
            m = k + int(i == 0)
            require(
                len(block) == m
                and all(len(row) == m and all(type(v) == int for v in row) for row in block)
            )
            require(all(block[j][l] == block[l][j] for j in range(m) for l in range(m)))
            for j in range(1, m + 1):
                require(
                    fmpq_mat([row[:j] for row in block[:j]]).det() > 0, "Gram determinant", i, j
                )
        print("Positive Gram blocks", len(G))
        self.f, self.F = radial(z)
        self.score(obj)

    def score(self, obj):
        G = self.G
        ratio = 256 * (self.f(0) + self.C + Q(G[0][0][0], 2 * N)) / (fac(8) * self.F(0))
        require(self.F(0) > 0 and 0 < ratio < Q(str(Fraction(obj["claim"]))))
        self.ratio = ratio
        print("Exact upper comparison", ratio)

    def inner(self, test, cap):
        return test(cap, Q(1), 2 - self.tau)

    def radial(self, ray_scale=11):
        require(ray_scale > 0)
        C, w0, h, c, G, k, tau, f, F = (
            self.C,
            self.w0,
            self.h,
            self.c,
            self.G,
            self.k,
            self.tau,
            self.f,
            self.F,
        )
        R = (tau / (2 + tau)) ** 2
        n = int((16 - 16 * R) / (1 - 16 * R))
        print("Maximum number needed", n)
        for m in range(1, n + 1):
            require(m * w0 - comb(m, 2) * h <= C)
        print("Rays", ray(F(ray_scale * X)), ray(-f(2 + tau + ray_scale * X)))
        V = [v * (2 - X) ** self.e for v in cheb(2 * X - 3, k)]
        D = sum(a * v for a, v in zip(G[0][0][1:], V))
        for block in G:
            D += bilinear([row[-k:] for row in block[-k:]], V, V) / 2
        E = Poly([Q((-8) ** i, fac(i)) for i in range(154)])
        approx = [(2 * N) * f * q for q in (E, E - E[153] * X**153)]

        def test(cap, l, r):
            return sum(interval(cap - j, l, r) for j in approx)

        a = self.inner(test, C - D)
        w = profile(1 + (X - 2) / tau, c)
        b = sum(test(C - D - m * w + comb(m, 2) * h, 2 - tau, Q(2)) for m in range(n + 1))
        d = test(w0 * (1 - (X - 2) / tau) ** self.tail, Q(2), 2 + tau)
        print("Radial cells", a, b, d)

    def angular(self, r, s, offset, taper):
        # Return (r*s)^p K for t=offset/(2 sqrt(rs)), leaving out
        # (2-r)^e(2-s)^e if taper is false.
        k, p = self.k, self.p
        v = cheb(2 * r - 3, k)
        w = cheb(2 * s - 3, k)
        yy = (offset**2) / 4
        D = r * s
        L = [yy**i * D ** (p - i) for i in range(p + 1)]
        K = A.from_dict({})
        for M, poly in zip(self.G, angles(p)):
            H = bilinear([row[-k:] for row in M[-k:]], v, w)
            K += H * sum(poly[2 * j] * L[j] for j in range(poly.degree() // 2 + 1))
        if taper:
            K *= ((2 - r) * (2 - s)) ** self.e
        return K

    def long(self):
        r, s = 1 + x, 1 + y
        P = -self.angular(r, s, (x + y) * (1 - u), False)
        print("Long, zero weight", P.degrees(), cells(bernstein(P)))
        t = self.tau
        r, s = 1 + t * x, 1 + t * y
        L = x + y
        P = (
            -self.angular(r, s, t * L * (1 - u), True)
            - self.h * (r * s) ** self.p * ((1 - L * u) * (1 - L * (2 - u))) ** self.tail
        )

        # In this box the charged region is (x+y)(2-u)<=1.
        def cover(B, lo, hi, depth):
            if B.min() >= 0 or (lo[0] + lo[1]) * (2 - hi[2]) >= 1:
                return 1
            require(depth < 100, "long unresolved", lo, hi)
            j = depth % 3
            mid = (lo[j] + hi[j]) / 2
            a, b = split(B.swapaxes(0, j))
            l = lo.copy()
            h = hi.copy()
            l[j] = h[j] = mid
            return cover(a.swapaxes(0, j), lo, h, depth + 1) + cover(
                b.swapaxes(0, j), l, hi, depth + 1
            )

        print("Long, nonzero weight", P.degrees(), cover(bernstein(P), [Q(0)] * 3, [Q(1)] * 3, 0))
