"""Continuous tests over both types of short triangles. Uses rational Taylor
bounds and directed rounding of Bernstein coefficients as in cyclic/verify.py.
"""

import sys, time
from functools import cached_property, lru_cache
from math import comb, lcm, factorial as fac
from itertools import product
import numpy as np
from flint import fmpz_mat

from scalar import Input, X, P, Q, N, check
from pairs import prior, kernel, x, y, u, split, cells
from partner_check import transform

sys.path.insert(0, str(prior / "cyclic"))
from verify import Triangle, halve


class Triangles:
    fixed = Triangle.fixed
    expbounds = Triangle.expbounds
    order = 12
    Y = 2**96

    def __init__(self, m, i):
        self.m = m
        self.labels = i, i, 0
        self.p = m.p
        self.scale = m.scale
        self.L = 2**39
        self.label = i

    def vals(self, v):
        m = self.m
        return [m.r[i] + m.width[i] * t for i, t in zip(self.labels, v)]

    def cyclic(self):
        r = self.vals([x, y, u])
        K = 0
        for l, h, j in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
            K -= (
                kernel(self.m, self.labels[l], self.labels[h], r[l], r[h], r[l] + r[h] - r[j])
                * r[j] ** self.p
            )
        return K

    def blocks(self, a, region=(0, 0, 0), size=16):
        if size == 1:
            yield region, a
            return
        size //= 2
        for path, b in halve(a):
            k = tuple(v + t * size for v, t in zip(region, path))
            if k[0] <= k[1] and (self.label or k[1] <= k[2]):
                yield from self.blocks(b, k, size)

    @lru_cache(None)
    def derivs(self, i):
        f = self.m.H[i] / self.scale
        v = [f]
        for j in range(self.order + 1):
            f = (f.derivative() - 8 * f) / (j + 1)
            v.append(f)
        return v

    @lru_cache(None)
    def multinomial(self, l):
        w = self.m.width
        a = [(2 if j != l else -1) * w[i] for j, i in enumerate(self.labels)]
        check(sum(abs(t) for t in a) <= 5)
        rows = []
        for n in range(self.order + 1):
            entries = []
            for i in range(n + 1):
                for j in range(n - i + 1):
                    k = n - i - j
                    v = comb(n, i) * comb(n - i, j) * a[0] ** i * a[1] ** j * a[2] ** k
                    entries.append(((i, j, k), int(v.p), int(v.q)))
            rows.append(entries)
        return rows

    @lru_cache(384)
    def ridge(self, l, cen):
        # The long output opposite the l-th input has parameter
        # cen + (a0*v0 + a1*v1 + a2*v2)/32 where v ranges in [-1,1]^3.
        i = self.labels[l]
        r = Q(5, 32)
        check(1 < cen - r and cen + r < 8)
        elo, ehi = self.expbounds
        el, eu = elo(8 * cen), ehi(8 * cen)
        check(el > 0)
        q = np.zeros((self.order + 1,) * 3, dtype=object)
        err = Q(0)
        D = self.derivs(i)
        for k, row in enumerate(self.multinomial(l)):
            f = D[k](cen) / 32**k
            a, b = sorted((f * el, f * eu))
            z = int(self.Y * a)
            err += max(abs(a * self.Y - z), abs(b * self.Y - z)) * 5**k
            for index, num, den in row:
                q[index] = z * num // den
                err += 1
        norm = sum(abs(x) for x in D[-1](cen + r * X).coeffs())
        err += self.Y * norm * ehi(8 * (cen - r)) * r ** (self.order + 1)
        q[0, 0, 0] += int(err) + 1
        return q

    @lru_cache(None)
    def basis(self, i, h):
        # Degree d Bernstein coefficients of s^p v^j, scaled to integers.
        s = self.m.r[i] + self.m.width[i] * (h + X) / 16
        b = int(s.denom())
        D = lcm(*(comb(self.d, j) for j in range(self.d + 1)))
        T = np.zeros((self.d + 1, self.order + 1), dtype=object)
        for j in range(self.order + 1):
            f = s.numer() ** self.p * (2 * X.numer() - 1) ** j
            check(f.degree() <= self.d)
            for k, c in enumerate(f.coeffs()):
                T[k, j] = int(c)
        Z = (transform(self.d) @ T) * D
        check(np.all(Z % fac(self.d) == 0))
        return fmpz_mat((Z // fac(self.d)).tolist()), D * b**self.p

    def correction(self, idx):
        t = self.vals([Q(2 * h + 1, 32) for h in idx])
        H = sum(self.ridge(l, 2 * sum(t) - 3 * t[l]) for l in range(3))
        divisor = self.Y
        for l, i in enumerate(self.labels):
            T, d = self.basis(i, idx[l])
            divisor *= d
            v = H.swapaxes(0, l)
            M = T * fmpz_mat(v.reshape((self.order + 1, -1)).tolist())
            H = (
                np.array(M.entries(), dtype=object)
                .reshape((self.d + 1,) + v.shape[1:])
                .swapaxes(0, l)
            )
        a = [int((-h * self.L) // divisor) for h in H.flat]
        check(min(a) > -(1 << 60) and max(a) < 1 << 60)
        return np.asarray(a, dtype=np.int64).reshape(H.shape)

    def bounds(self, l, lo, hi):
        a, b = self.vals([v / 16 for v in lo]), self.vals([v / 16 for v in hi])
        return (2 * sum(a) - 2 * a[l] - b[l], 2 * sum(b) - 2 * b[l] - a[l])

    def bonus(self, l, idx):
        i = self.labels[l]
        r = self.vals([(h + t) / 16 for t, h in zip((x, y, u), idx)])
        b = 2 * sum(r) - 3 * r[l]
        p = (
            (r[0] * r[1] * r[2]) ** self.p
            * self.m.charge(i, r[l])
            * (1 - (b - self.m.T[i]) / self.m.tau) ** 2
        )
        return self.fixed(p, self.d)

    def cover(self, c, w, l, lo, hi, depth=0):
        if c.min() >= 0 and w.min() >= 0:
            return 1
        b, B = self.bounds(l, lo, hi)
        limit = self.m.T[self.labels[l]] + self.m.tau
        if b >= limit:
            return cells(c)
        if B <= limit:
            return cells(w)
        check(depth < 90, "triangle boundary", lo, hi)
        j = depth % 3
        left, right = hi.copy(), lo.copy()
        left[j] = right[j] = (lo[j] + hi[j]) / 2
        return sum(
            self.cover(a.swapaxes(0, j), b.swapaxes(0, j), l, *q, depth + 1)
            for a, b, q in zip(
                split(c.swapaxes(0, j)), split(w.swapaxes(0, j)), [(lo, left), (right, hi)]
            )
        )

    def cell(self, c0, idx):
        lo = [Q(v) for v in idx]
        hi = [v + 1 for v in lo]
        c = c0 + self.correction(idx)
        if c.min() >= 0:
            return 1
        active = [
            l
            for l, i in enumerate(self.labels)
            if self.bounds(l, lo, hi)[0] < self.m.T[i] + self.m.tau
        ]
        if not active:
            return cells(c)
        check(len(active) == 1, "overlap", idx)
        l = active[0]
        return self.cover(c, c + self.bonus(l, idx), l, lo, hi)

    def run(self):
        st = time.monotonic()
        q = self.cyclic()
        self.d = max(
            max(map(int, q.degrees())),
            self.p + self.order,
            self.p + max(len(a) - 3 for a in self.m.pr) + 2,
        )
        b = self.fixed(q, self.d)
        tot, n = 0, 0
        print("Triangle", self.labels, "degree", self.d, flush=True)
        for idx, c in self.blocks(b):
            try:
                tot += self.cell(c, idx)
            except Exception:
                print("Failed at box", idx, flush=True)
                raise
            n += 1
            if n == 1 or n % 250 == 0:
                print(
                    "Blocks",
                    n,
                    "terminal",
                    tot,
                    "seconds",
                    round(time.monotonic() - st, 2),
                    flush=True,
                )
        check(n == [comb(18, 3), 16 * comb(17, 2)][self.label])
        print("Triangle", self.labels, "passed", n, "blocks,", tot, "terminal cells", flush=True)


if __name__ == "__main__":
    m = Input(sys.argv[1])
    for i in [0, 1] if len(sys.argv) == 2 else [int(sys.argv[2])]:
        Triangles(m, i).run()
