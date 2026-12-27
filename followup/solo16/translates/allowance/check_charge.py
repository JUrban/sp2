"""Parity charges for the three-layer angular test. Integer and rational checks."""

import sys, json, time
from pathlib import Path
from math import comb, factorial as fac
from fractions import Fraction

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from active import (
    Active,
    Q,
    Poly,
    N,
    X,
    x,
    y,
    u,
    cheb,
    bilinear,
    require,
    cells,
    bernstein,
    ray,
    interval,
)
from partner_check import split


class Check(Active):
    def __init__(self, obj):
        super().__init__(obj)
        self.tau = Q(obj["tau"])
        self.b = b = obj["add"]
        self.cap = m = obj["cap"]
        self.ng = g = (len(b) - 7) // 3
        require(
            0 < self.tau < Q(7, 8) and type(m) == int and m > 0 and g > 0 and len(b) == 7 + 3 * g
        )
        require(all(type(v) == int and v >= 0 for v in b))
        for i in range(3):
            cost = b[i % 2]
            penalty = b[2 + i % 2]
            require(max(b[4 + i], *self.profile(i)) <= m * penalty)
            require(all(j * b[4 + i] - comb(j, 2) * penalty <= cost for j in range(m + 1)))
        sig = sum(g(0) for g in self.F)
        upper = self.f[0](0) + Q(self.G[0][0][0], 2 * N) + b[0] + Q((N + 1) * b[1], N)
        ratio = 512 * upper / (fac(8) * sig)
        require(0 < ratio < Q(str(Fraction(obj["claim"]))))
        print("Full price check", ratio)

    def profile(self, i):
        return [0] + self.b[7 + self.ng * i : 7 + self.ng * (i + 1)]

    def price(self, i, s):
        v = 1 - (1 + self.lo[i] - s) / self.tau
        return sum(
            a * comb(self.ng, j) * v**j * (1 - v) ** (self.ng - j)
            for j, a in enumerate(self.profile(i))
        )

    def radial(self):
        g, h, j = self.F
        S = [g + h + j, g - h + j]
        for t in range(self.nf):
            a = Q(2 * t, self.nf) - 1
            r = a + Q(2, self.nf)
            S.append(g + (a + r) * h / 2 + (2 * a * r - 1) * j)
        print("Dual rays", *[ray(w(11 * X)) for w in S])
        for i, q in enumerate(self.f):
            print("Physical ray", i, ray(-q(1 + self.lo[i] + self.tau + 11 * X)))
        k = self.k
        E = Poly([Q((-8) ** i, fac(i)) for i in range(180)])
        for i, l in enumerate(self.lo):
            V = [v * (1 + l - X) for v in cheb(2 * (X - l) - 1, k)]
            v = self.G[0][0][1 + i * k : 1 + (i + 1) * k]
            d = sum(a * b for a, b in zip(v, V))
            for j in range(len(self.G)):
                M = self.mat(i, i, j)
                if M is not None:
                    d += bilinear(M, V, V) * (X if j % 2 else 1) / 2
            B = 1 + l

            def check(q, s, t):
                return sum(
                    interval(q - (2 if i == 0 else 1) * N * self.f[i] * e, s, t)
                    for e in [E, E - E[179] * X**179]
                )

            base = self.b[i % 2] - d
            print(
                "Short",
                i,
                check(base, l, B - self.tau),
                *[
                    check(
                        base - m * self.price(i, X) + comb(m, 2) * self.b[2 + i % 2],
                        B - self.tau,
                        B,
                    )
                    for m in range(self.cap + 1)
                ],
            )
            print("Long", i, check(self.b[4 + i] * (1 - (X - B) / self.tau) ** 2, B, B + self.tau))

    def pairs(self):
        super().pairs()
        # x determines the sum of input excesses. The output excesses sum
        # to twice this sum, plus a possible 1-beta offset for C,C.
        for i, j in [(0, 0), (0, 1), (1, 1), (0, 2)]:
            extra = 1 - self.beta if i == j == 1 else Q(0)
            tau = self.tau
            for z0, z1 in [(extra, tau), (max(tau, extra), 2 * tau)]:
                if z0 >= z1:
                    continue
                z = z0 + (z1 - z0) * x
                v = (z - extra) / 2
                r = self.lo[i] + v * y
                s = self.lo[j] + v * (1 - y)
                e = z * u if z1 == tau else (z - tau) + (2 * tau - z) * u
                f = z - e
                limit = self.cut if j == 2 else 2
                t = r + s - limit - e
                K = self.angular(r, s, t, i, j, True)
                P = (
                    (r * s) ** self.p
                    * self.b[2 + (i != j and j == 1)]
                    * ((1 - e / tau) * (1 - f / tau)) ** 2
                )
                print("Pair prices", i, j, z0, z1, cells(bernstein(-K - P)), flush=True)

    def triangles(self, case=0):
        i, j = [(0, 0), (1, 0), (2, 0), (1, 2)][case]
        labels = [i, i, j]
        kinds = [[0, 0, 0], [1, 1, 2], [2, 2, None], [None, None, 0]][case]
        R = [self.lo[h] + v for h, v in zip(labels, (x, y, u))]
        r, s, a = R
        K = self.angular(r, s, (r + s - a) * (-1 if case == 3 else 1), i, i, True) * a**self.p
        K += self.angular(a, r, r + a - s, j, i, True) * s**self.p
        K += self.angular(a, s, s + a - r, j, i, True) * r**self.p
        self.d = max(2 * self.p + self.k, self.order + self.p, self.p + self.ng + 2)
        B = self.fixed(-K, self.d)
        tot, n, extra, nprice = 0, 0, 0, 0
        start = time.time()
        for idx, c in self.pieces(B, case):
            a0 = [self.lo[h] + Q(k, 16) for h, k in zip(labels, idx)]
            cand = [
                m
                for m, h in enumerate(kinds)
                if h is not None and 2 * sum(a0) - 3 * a0[m] - Q(1, 16) < 1 + self.lo[h] + self.tau
            ]
            require(len(cand) <= 1)
            if c.min() < 0 or cand:
                c = c + self.correction(idx, case)
                extra += 1
            try:
                if not cand or c.min() >= 0:
                    tot += cells(c)
                else:
                    m = cand[0]
                    q = [a + v / 16 for a, v in zip(a0, (x, y, u))]
                    e = 2 * sum(q) - 3 * q[m] - 1 - self.lo[kinds[m]]
                    charge = self.price(labels[m], q[m]) * (1 - e / self.tau) ** 2
                    W = self.fixed((q[0] * q[1] * q[2]) ** self.p * charge, self.d)
                    # In these coordinates the cutoff has the usual form 2(x+y)-u.
                    lo = a0.copy()
                    # Convert to the 'cover' units, with the offset chosen so
                    # 16 + 2(lo_0+lo_1)-lo_2 equals 16 times the excess.
                    lo[m] += 2 + self.lo[kinds[m]]
                    lo = [16 * v for v in lo]
                    lo[2], lo[m] = lo[m], lo[2]
                    hi = [v + 1 for v in lo]
                    tot += self.cover(c.swapaxes(2, m), (c + W).swapaxes(2, m), lo, hi, 0)
                    nprice += 1
            except ValueError:
                print("Failure on case", case, idx, flush=True)
                raise
            n += 1
            if n % 500 == 0:
                print("Progress", case, n, extra, nprice, round(time.time() - start, 1), flush=True)
        require(n == (16 * 136 if case else comb(18, 3)))
        print("Case", case, "boxes", n, "radial", extra, "priced", nprice, "terminal", tot)


if __name__ == "__main__":
    m = Check(json.loads(Path(sys.argv[1]).read_text()))
    m.radial()
    m.pairs()
    for i in range(4):
        m.triangles(i)
    print("All checks passed.")
