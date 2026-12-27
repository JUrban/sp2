"""Run the radial, matrix, pair and triangle checks for argument.md."""

import json, sys, math
from pathlib import Path
import numpy as np
from flint import fmpz_mat
from functools import lru_cache
from tests16 import Test, Q, Poly, N, A, X, x, y, u, profile, fac, comb, require, cells, split
from partner_check import transform
from functools import cached_property
from math import lcm
from itertools import product


# Variables x,y,u of partner_check have range [0,1] in whole-domain tests.
class Triangle(Test):
    order = 12
    Y = 2**96

    def cyclic(self):
        r, s, a = 1 + x, 1 + y, 1 + u
        K = -self.angular(r, s, r + s - a, True) * a**self.p
        return K + K.compose(y, u, x) + K.compose(u, x, y)

    def fixed(self, P, d):
        # Denominator of certificate coefficients is self.scale. Compute lower
        # Bernstein coefficients at degree d on [0,1]^3 in units 1/self.L.
        require(max(P.degrees()) <= d)
        a = np.zeros((d + 1,) * 3, dtype=object)
        terms = P.to_dict()
        den = math.lcm(*(int(v.q) for v in terms.values()))
        for index, q in terms.items():
            a[index] = int(q.p) * (den // int(q.q))
        for j in range(3):
            b = a.swapaxes(0, j)
            a = (transform(d) @ b.reshape((d + 1, -1))).reshape(b.shape).swapaxes(0, j)
        a = (self.L * a) // (self.scale * den * fac(d) ** 3)
        peak = max(abs(i) for i in a.flat)
        require(peak < 1 << 60)
        return np.asarray(a, dtype=np.int64)

    def blocks(self, a, region=(0, 0, 0), size=16):
        # Symmetry permits keeping just the boxes with sorted interval labels.
        if size == 1:
            yield region, a
            return
        size //= 2
        for path, b in halve(a):
            q = tuple(r + i * size for r, i in zip(region, path))
            if q[0] <= q[1] <= q[2]:
                yield from self.blocks(b, q, size)

    @cached_property
    def derivs(self):
        f = self.f * (2 * N) / self.scale
        v = [f]
        for j in range(self.order + 1):
            f = (f.derivative() - 8 * f) / (j + 1)
            v.append(f)
        return v

    @cached_property
    def expbounds(self):
        # Taylor polynomials enclose exp(-t) for all t>=0.
        b = Poly([Q((-1) ** i, fac(i)) for i in range(257)])
        return b - b[256] * X**256, b

    @lru_cache(None)
    def ridge(self, j):
        # b=b0+B/32 with B=2v1+2v2-v3 and v_i in [-1,1].
        # Construct polynomial majorant sum q_k*B^k/Y.
        cen = 3 + Q(2 * j + 3, 32)
        r = Q(5, 32)
        elo, ehi = self.expbounds
        el, eu = elo(8 * cen), ehi(8 * cen)
        require(el > 0)
        q = []
        err = Q(0)
        for k, f in enumerate(self.derivs[:-1]):
            v = f(cen) / 32**k
            a, b = sorted((v * el, v * eu))
            z = int(self.Y * a)
            q.append(z)
            err += max(abs(a * self.Y - z), abs(b * self.Y - z)) * 5**k
        # Taylor remainder. Bound the polynomial part of the normalized
        # derivative on the entire segment by its l1 norm after recentering.
        norm = sum(abs(x) for x in self.derivs[-1](cen + r * X).coeffs())
        err += self.Y * norm * ehi(8 * (cen - r)) * r ** (self.order + 1)
        q[0] += int(err) + 1
        H = np.zeros((self.order + 1,) * 3, dtype=object)
        for i, k, l in product(range(self.order + 1), repeat=3):
            n = i + k + l
            if n <= self.order:
                H[i, k, l] = q[n] * comb(n, i) * comb(k + l, k) * 2 ** (i + k) * (-1) ** l
        return H

    @cached_property
    def denom(self):
        return 16**self.p * lcm(*(comb(self.d, i) for i in range(self.d + 1)))

    @lru_cache(None)
    def basis(self, i):
        # Column l gives Bernstein coefficients of r^p v^l,
        # r=1+(i+X)/16, v=2X-1, in units of 1/denom.
        T = np.zeros((self.d + 1, self.order + 1), dtype=object)
        for l in range(self.order + 1):
            p = (16 + i + X) ** self.p * (2 * X - 1) ** l
            require(p.degree() <= self.d)
            for j, c in enumerate(p.coeffs()):
                T[j, l] = int(c)
        Z = transform(self.d) @ T
        Z = Z * (self.denom // 16**self.p)
        require(np.all(Z % fac(self.d) == 0))
        return fmpz_mat((Z // fac(self.d)).tolist())

    def correction(self, idx):
        i, j, k = idx
        T = (
            self.ridge(2 * i + 2 * j - k)
            + self.ridge(2 * i + 2 * k - j).transpose(0, 2, 1)
            + self.ridge(2 * j + 2 * k - i).transpose(2, 0, 1)
        )
        # Three successive matrix products with integer entries.
        for axis in range(3):
            t = T.swapaxes(0, axis)
            v = self.basis(idx[axis]) * fmpz_mat(t.reshape((self.order + 1, -1)).tolist())
            T = (
                np.array(v.entries(), dtype=object)
                .reshape((self.d + 1,) + t.shape[1:])
                .swapaxes(0, axis)
            )
        divisor = self.denom**3 * self.Y
        # Negate, then round down.
        arr = [int((-a * self.L) // divisor) for a in T.flat]
        require(max(arr) < 1 << 60 and min(arr) > -(1 << 60))
        return np.asarray(arr, dtype=np.int64).reshape(T.shape)

    def local_w(self, idx):
        i, j, k = idx
        r, s, a = 1 + (i + x) / 16, 1 + (j + y) / 16, 1 + (k + u) / 16
        b = 2 * (r + s) - a
        W = profile(1 + (a - 2) / self.tau, self.c) * (1 - (b - 2) / self.tau) ** self.tail
        return self.fixed((r * s * a) ** self.p * W, self.d)

    degree_floor = 0

    def triangles(self):
        self.L = 2**42
        P = self.cyclic()
        self.d = max(
            self.degree_floor,
            self.order + self.p,
            max(map(int, P.degrees())),
            self.p + self.tail + len(self.c) - 1,
        )
        B = self.fixed(P, self.d)
        tot, n = 0, 0
        for idx, a in self.blocks(B):
            i, j, k = idx
            # The first two lengths cannot be the output of a charged pair.
            # The other two b's are at least 3-1/16.
            c = a + self.correction(idx)
            w = None
            if 1 + Q(2 * i + 2 * j - k - 1, 16) < self.tau:
                w = c + self.local_w(idx)
            try:
                tot += self.cover(c, w, [Q(v) for v in idx], [Q(v + 1) for v in idx], 0)
            except ValueError:
                print("Failed at box", idx)
                raise
            n += 1
        require(n == comb(18, 3))
        print("Triangle boxes", n, "terminal cells", tot)

    def cover(self, c, w, lo, hi, depth):
        if c.min() >= 0:
            return 1
        l = 16 + 2 * (lo[0] + lo[1]) - hi[2]
        r = 16 + 2 * (hi[0] + hi[1]) - lo[2]
        if w is None or l >= 16 * self.tau:
            return cells(c)
        if r <= 16 * self.tau:
            return cells(w)
        require(depth < 92, "threshold", lo, hi)
        j = depth % 3
        mid = (lo[j] + hi[j]) / 2
        low = lo.copy()
        high = hi.copy()
        low[j] = high[j] = mid
        return sum(
            self.cover(a.swapaxes(0, j), b.swapaxes(0, j), *q, depth + 1)
            for a, b, q in zip(
                split(c.swapaxes(0, j)), split(w.swapaxes(0, j)), [(lo, high), (low, hi)]
            )
        )


def halve(a, j=0):
    if j == 3:
        yield (), a
        return
    for bit, x0 in enumerate(split(a.swapaxes(0, j))):
        for path, v in halve(x0.swapaxes(0, j), j + 1):
            yield (bit,) + path, v


if __name__ == "__main__":
    file = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("witness.json")
    data = json.loads(file.read_text())
    m = Triangle(data)
    m.radial()
    m.long()
    m.triangles()
    print("Lattice density <", data["claim"])
