"""Certified inequalities for the three-layer method. No optimizer required."""

import sys, json, time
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


class Three(Triangle):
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
        self.k = k = (len(G[0]) - 1) // 2
        self.p = p = len(G) // 2
        require(k > 0 and p > 0 and len(G) == 2 * p + 1)
        self.G = G
        for i, m in enumerate(G):
            n = k * (2 - i % 2) + int(i == 0)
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
        self.H = [Ridge(g, unit * (1 if i == 0 else 2)) for i, g in enumerate(f)]
        self.D = Ridge(f[0], unit, 1 - beta)
        self.L = 2**41
        polys = [Poly([1]), X]
        for j in range(1, 2 * p):
            polys.append(((2 * j + 14) * X * polys[-1] - j * polys[-2]) / (j + 14))
        self.angpolys = polys

    def mat(self, i, j):
        k = self.k
        G = self.G[j]
        if j % 2:
            return G if i == 2 else None
        a = (i == 2) * k + int(j == 0)
        b = (i > 0) * k + int(j == 0)
        return [v[b : b + k] for v in G[a : a + k]]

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
            print("Physical ray", i, ray(-q((2 if i < 2 else self.beta) + 11 * X)))
        k = self.k
        V = [v * (2 - X) for v in cheb(2 * X - 3, k)]
        E = Poly([Q((-8) ** i, fac(i)) for i in range(154)])
        for i in [0, 1]:
            v = self.G[0][0][1 + i * k : 1 + (i + 1) * k]
            d = sum(a * b for a, b in zip(v, V))
            for j in range(len(self.G)):
                M = self.mat(2 * i, j)
                if M is not None:
                    d += bilinear(M, V, V) * (X if j % 2 else 1) / 2
            print(
                "Compact radial",
                i,
                *[interval(-d - (2 - i) * N * f[i] * e, 1, 2) for e in [E, E - E[153] * X**153]],
            )

    def angular(self, r, s, d, col, taper=False):
        k, p = self.k, self.p
        v = cheb(2 * r - 3, k)
        w = cheb(2 * s - 3, k)
        T = [(d / 2) ** (2 * j) * (r * s) ** (p - j) for j in range(p + 1)]
        K = A.from_dict({})
        for i, poly in enumerate(self.angpolys):
            M = self.mat(col, i)
            if M is None:
                continue
            val = sum(poly[2 * j + i % 2] * T[j] for j in range(i // 2 + 1))
            if i % 2:
                val *= d / 2
            K += val * bilinear(M, v, w)
        if taper:
            K *= (2 - r) * (2 - s)
        return K

    def pairs(self):
        r, s = 1 + x, 1 + y
        for i in (0, 1, 2):
            lo = self.cut - r - s if i == 2 else 0
            d = lo + (r + s - 2 - lo) * u
            f = -self.angular(r, s, d, i)
            print("Uncharged pair", i, f.degrees(), cells(bernstein(f)))

    # Remaining terms use local Taylor estimates.
    def tensor(self, T, idx):
        for axis in range(3):
            t = T.swapaxes(0, axis)
            v = self.basis(idx[axis]) * fmpz_mat(t.reshape((self.order + 1, -1)).tolist())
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
        if case == 2:
            T = self.D.ridge(arg)
        else:
            f = self.H[case]
            T = (
                self.H[2 * case].ridge(arg)
                + f.ridge(2 * i + 2 * k - j).transpose(0, 2, 1)
                + f.ridge(2 * j + 2 * k - i).transpose(2, 0, 1)
            )
        return self.tensor(T, idx)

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
        r, s, a = 1 + x, 1 + y, 1 + u
        if case < 2:
            K = self.angular(r, s, r + s - a, case * 2, True) * a**self.p
            K += self.angular(a, r, r + a - s, case, True) * s**self.p
            K += self.angular(a, s, s + a - r, case, True) * r**self.p
        else:
            if self.cut == self.beta:
                return
            require(self.cut == self.beta + 1)
            K = self.angular(r, s, self.beta + u - r - s, 2, False) * a**self.p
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
    m = Three(json.loads(Path(sys.argv[1]).read_text()))
    m.radial()
    m.pairs()
    for i in range(3):
        m.triangles(i)
    print("All three-layer inequalities passed.")
