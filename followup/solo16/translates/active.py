"""Certified inequalities for the three-layer method. No optimizer required."""

import sys, json, time
from math import lcm
from functools import lru_cache
from pathlib import Path
import numpy as np
from math import factorial as fac, comb
from fractions import Fraction
from functools import cached_property
from flint import fmpz_mat

top = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(top / "cyclic"), str(top)]
from verify import Triangle, halve
from partner_check import (
    Q,
    Poly,
    N,
    A,
    X,
    x,
    y,
    u,
    cheb,
    bilinear,
    fmpq_mat,
    require,
    cells,
    bernstein,
    radial,
    transform,
)


def ray(q, depth=0):
    # The two substitutions t=X/(2+X), t=1+2X correspond to
    # midpoint splits in the compact coordinate t/(1+t).
    c = q.numer().coeffs()
    if min(c) >= 0:
        return 1
    require(depth < 80 and c[0] >= 0 and c[-1] >= 0, "ray", depth)
    a = Poly(Poly(q.coeffs()[::-1])(2 * X + 1).coeffs()[::-1])
    return ray(a, depth + 1) + ray(q(2 * X + 1), depth + 1)


def interval(q, l, r):
    a = q(l + (r - l) * X)
    require(a(0) > 0 and a(1) > 0)
    return ray(Poly(a.coeffs()[::-1])(X + 1))


class Ridge(Triangle):
    def __init__(self, f, unit, shift=0):
        self.f = f
        self.scale = unit
        self.shift = shift

    @cached_property
    def expbounds(self):
        # The parent routine uses 8 times the unshifted center.
        lo, hi = super().expbounds
        return lo(X + 8 * self.shift), hi(X + 8 * self.shift)

    @cached_property
    def derivs(self):
        # Evaluate the physical polynomial at the shifted location.
        self.f = self.f(X + self.shift)
        return super().derivs


class Active(Triangle):
    def __init__(self, obj):
        z = obj["z"]
        G = obj["G"]
        self.scale = unit = obj["unit"]
        self.beta = beta = Q(obj["beta"])
        self.cut = cut = Q(obj["cut"])
        self.nf = obj["nf"]
        require(type(unit) == int and unit > 0 and 0 < beta <= cut <= 2 and cut <= 1 + beta)
        require(type(self.nf) == int and self.nf > 0)
        require(len(z) == 3 and all(type(x0) == int for v in z for x0 in v))
        self.k = k = (len(G[0]) - 1) // 3
        self.p = p = len(G) // 2
        require(k > 0 and p > 0 and len(G) == 2 * p + 1)
        self.G = G
        for i, m in enumerate(G):
            n = k * (3 - i % 2) + int(i == 0)
            require(len(m) == n and all(len(r) == n and all(type(a) == int for a in r) for r in m))
            require(m == [list(r) for r in zip(*m)])
            for j in range(1, n + 1):
                require(fmpq_mat([r[:j] for r in m[:j]]).det() > 0, "PSD", i, j)
        f, h = zip(*(radial(row) for row in z))
        self.f = f
        self.F = h
        sig = sum(g(0) for g in h)
        ratio = 512 * (f[0](0) + Q(G[0][0][0], 2 * N)) / (fac(8) * sig)
        claim = Q(str(Fraction(obj["claim"])))
        require(sig > 0 and 0 < ratio < claim)
        print("Gram", len(G), "upper bound", obj["claim"])
        require(0 < beta <= 1 and cut == 1 + beta)
        self.lo = [Q(1), Q(1), beta]
        self.H = [Ridge(f[0], unit), Ridge(f[1], unit * 2), Ridge(f[2], unit * 2)]
        self.S2 = Ridge(f[2], unit * 2, beta - 1)
        self.S0 = Ridge(f[0], unit, 1 - beta)
        self.L = 2**41
        polys = [Poly([1]), X]
        for j in range(1, 2 * p):
            polys.append(((2 * j + 14) * X * polys[-1] - j * polys[-2]) / (j + 14))
        self.angpolys = polys

    def mat(self, i, j, m):
        k = self.k
        if m % 2 and min(i, j) == 0:
            return None
        a = (i - m % 2) * k + int(m == 0)
        b = (j - m % 2) * k + int(m == 0)
        return [v[b : b + k] for v in self.G[m][a : a + k]]

    def radial(self):
        f = self.f
        g, h, j = self.F
        S = [g + h + j, g - h + j]
        for t in range(self.nf):
            a = Q(2 * t, self.nf) - 1
            b = a + Q(2, self.nf)
            S.append(g + (a + b) * h / 2 + (2 * a * b - 1) * j)
        print("Dual rays", *[ray(w(11 * X)) for w in S])
        for i, q in enumerate(f):
            print("Physical ray", i, ray(-q((1 + self.lo[i]) + 11 * X)))
        k = self.k
        E = Poly([Q((-8) ** i, fac(i)) for i in range(154)])
        for i, l in enumerate(self.lo):
            V = [v * (1 + l - X) for v in cheb(2 * (X - l) - 1, k)]
            v = self.G[0][0][1 + i * k : 1 + (i + 1) * k]
            d = sum(a * b for a, b in zip(v, V))
            for j in range(len(self.G)):
                M = self.mat(i, i, j)
                if M is not None:
                    d += bilinear(M, V, V) * (X if j % 2 else 1) / 2
            print(
                "Compact radial",
                i,
                *[
                    interval(-d - (2 if i == 0 else 1) * N * f[i] * e, l, 1 + l)
                    for e in [E, E - E[153] * X**153]
                ],
            )

    def angular(self, r, s, d, i, j, taper=False):
        k, p = self.k, self.p
        v = cheb(2 * (r - self.lo[i]) - 1, k)
        w = cheb(2 * (s - self.lo[j]) - 1, k)
        T = [(d / 2) ** (2 * a) * (r * s) ** (p - a) for a in range(p + 1)]
        K = A.from_dict({})
        for m, poly in enumerate(self.angpolys):
            M = self.mat(i, j, m)
            if M is None:
                continue
            val = sum(poly[2 * a + m % 2] * T[a] for a in range(m // 2 + 1))
            if m % 2:
                val *= d / 2
            K += val * bilinear(M, v, w)
        if taper:
            K *= (1 + self.lo[i] - r) * (1 + self.lo[j] - s)
        return K

    def pairs(self):
        for j in range(3):
            for i in range(j + 1):
                r, s = self.lo[i] + x, self.lo[j] + y
                lo = 0 if i == 0 else (self.cut if i == j == 1 else 0) - r - s
                hi = r + s - (self.cut if (i, j) == (0, 2) else 2)
                d = lo + (hi - lo) * u

                if (i, j) in ((1, 2), (2, 2)):
                    # The true lower cosine is -1. Enclose radii on a rational grid.
                    from math import isqrt

                    def radius(z, t):
                        n = 2**40
                        a = isqrt(int(z.p) * n * n // int(z.q))
                        b = 1 + isqrt(int(z.p + z.q) * n * n // int(z.q))
                        return (a + (b - a) * t) / n

                    a, b = radius(self.lo[i], x), radius(self.lo[j], y)
                    r, s = a * a, b * b
                    d = u * (r + s - 2) - (1 - u) * 2 * a * b
                f = -self.angular(r, s, d, i, j)
                print("Uncharged pair", i, j, f.degrees(), cells(bernstein(f)), flush=True)

    @cached_property
    def step(self):
        return lcm(16, int(self.beta.q))

    @cached_property
    def denom(self):
        return self.step**self.p * lcm(*(comb(self.d, i) for i in range(self.d + 1)))

    @lru_cache(None)
    def basis(self, i, label):
        T = np.zeros((self.d + 1, self.order + 1), dtype=object)
        for l in range(self.order + 1):
            p = (self.step * (self.lo[label] + (i + X) / 16)) ** self.p * (2 * X - 1) ** l
            require(p.degree() <= self.d)
            for j, c in enumerate(p.coeffs()):
                require(c.q == 1)
                T[j, l] = int(c)
        Z = transform(self.d) @ T
        Z = Z * (self.denom // self.step**self.p)
        require(np.all(Z % fac(self.d) == 0))
        return fmpz_mat((Z // fac(self.d)).tolist())

    def tensor(self, T, idx, labels):
        for axis in range(3):
            t = T.swapaxes(0, axis)
            v = self.basis(idx[axis], labels[axis]) * fmpz_mat(
                t.reshape((self.order + 1, -1)).tolist()
            )
            T = (
                np.array(v.entries(), dtype=object)
                .reshape((self.d + 1,) + t.shape[1:])
                .swapaxes(0, axis)
            )
        divisor = self.denom**3 * self.Y
        arr = [int((-a * self.L) // divisor) for a in T.flat]
        require(max(arr) < 1 << 60 and min(arr) > -(1 << 60))
        return np.asarray(arr, dtype=np.int64).reshape(T.shape)

    def correction(self, idx, case):
        i, j, k = idx
        arg = 2 * i + 2 * j - k
        if case == 3:
            T = self.S0.ridge(arg)
        else:
            f = self.S2 if case == 2 else self.H[case]
            T = f.ridge(2 * i + 2 * k - j).transpose(0, 2, 1) + f.ridge(
                2 * j + 2 * k - i
            ).transpose(2, 0, 1)
            if case != 2:
                T = T + self.H[2 * case].ridge(arg)
        return self.tensor(T, idx, [(0, 0, 0), (1, 1, 0), (2, 2, 0), (1, 1, 2)][case])

    def pieces(self, a, case, region=(0, 0, 0), size=16):
        if size == 1:
            yield region, a
            return
        size //= 2
        for path, b in halve(a):
            q = tuple(r + i * size for r, i in zip(region, path))
            if q[0] <= q[1] and (case or q[1] <= q[2]):
                yield from self.pieces(b, case, q, size)

    def triangles(self, case=0):

        i, j = [(0, 0), (1, 0), (2, 0), (1, 2)][case]
        r, s, a = self.lo[i] + x, self.lo[i] + y, self.lo[j] + u
        K = self.angular(r, s, (r + s - a) * (-1 if case == 3 else 1), i, i, True) * a**self.p
        K += self.angular(a, r, r + a - s, j, i, True) * s**self.p
        K += self.angular(a, s, s + a - r, j, i, True) * r**self.p
        self.d = max(2 * self.p + self.k, self.order + self.p)
        B = self.fixed(-K, self.d)
        tot, n, extra = 0, 0, 0
        start = time.time()
        for idx, c in self.pieces(B, case):
            if c.min() < 0:
                c = c + self.correction(idx, case)
                extra += 1
            try:
                tot += cells(c)
            except ValueError:
                print("Failure on case", case, idx, flush=True)
                raise
            n += 1
            if n % 500 == 0:
                print("Progress", case, n, extra, round(time.time() - start, 1), flush=True)
        require(n == (16 * 136 if case else comb(18, 3)))
        print("Case", case, "boxes", n, "radial", extra, "terminal", tot)


if __name__ == "__main__":
    m = Active(json.loads(Path(sys.argv[1]).read_text()))
    m.radial()
    m.pairs()
    for i in range(4):
        m.triangles(i)
    print("All three-layer inequalities passed.")
