"""Exact checks for four weighted functionals in the rounding lemma."""

from pathlib import Path
import sys, json
from functools import lru_cache
import numpy as np
from projection import LO, HI, H, N as minimum, R, E0, E1

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cyclic"))
from verify import Triangle
from partner_check import Q, Poly, N, A, X, x, y, u, fac, comb, require, cells, bernstein, split


# The cosine is used with t=2(r+s-a). For triangles t=t0+(3/16)v,
# with |v|<=1. Work with Taylor at a nearby multiple of a sixteenth.
@lru_cache(None)
def local_cos(t0):
    t0 = t0 - int(t0 + Q(1, 2))
    require(abs(t0) <= Q(1, 2))
    a = 2 * LO * t0
    z = Q(3, 8) * LO
    cs = sum((-1) ** j * a ** (2 * j) / fac(2 * j) for j in range(17))
    sn = sum((-1) ** j * a ** (2 * j + 1) / fac(2 * j + 1) for j in range(16))
    # Order 32 Taylor polynomials at zero for evaluating the coefficients.
    c = 10**18
    vals = [Q(int(c * (cs, -sn, -cs, sn)[j % 4] * z**j / fac(j)), c) for j in range(15)]
    err = 2 * (HI - LO) + 3 * 4**33 * Q(1, fac(33)) + z**15 / fac(15) + Q(15, c)
    require(sum(z**j / fac(j) for j in range(15)) < 4)
    err += 4**33 * Q(1, fac(33))
    require(err < Q(1, 10**10))
    return 1 - Poly(vals) + Q(1, 10**10)


def outer_cos():
    # 0 <= t <= 4H=3/4. Truncate 1-cos at the positive term of degree 26.
    require(8 * H * HI < 5)
    c = 10**18
    v = Poly(
        [0]
        + [
            Q(int(c * (-1) ** (j // 2 + 1) * (2 * LO) ** j / fac(j)), c) if j % 2 == 0 else Q(0)
            for j in range(1, 27)
        ]
    )
    return v + Q(13, c) + 2 * (HI - LO)


def apply(poly, t):
    v = A.from_dict({})
    for c in reversed(poly.coeffs()):
        v = v * t + c
    return v


def ramp(r):
    return 1 - (r - 1) / H


class Functional(Triangle):
    def score(self, obj):
        self.name = obj["goal"]
        self.price = obj["price"]
        require(type(self.price) == int and self.price > 0)
        require(self.name in ("n", "r", "e", "z") and self.p == 6)
        require(self.tau > H and self.tau < 2 * H and self.F(0) > 0)
        self.energy = self.name in ("e", "z")
        self.kappa = 6000 if self.name == "z" else 0
        if self.energy:
            self.degree_floor = self.p + 15
        self.limit = {"n": -2130, "r": Q(7, 2), "e": E0 - 100, "z": 282900}[self.name]
        val = (
            N * (self.f(0) + self.C - (LO / 2) ** 8 * self.F(0) / 16) + Q(self.G[0][0][0], 2)
        ) / self.price
        require(val < self.limit, self.name)
        if self.name == "z":
            cap = self.f(0) + self.C + Q(self.G[0][0][0], 2 * N)
            require(cap > 0 and (LO / 2) ** 8 * self.F(0) > Q(159, 10) * cap)
            print("Covolume above 15.9")
        print(
            "Functional upper comparison",
            self.name,
            int(val * 1000) + 1,
            "/ 1000, target",
            self.limit,
        )

    def inner(self, test, cap):
        w = ramp(X)
        b = {"n": -w, "r": w * (X - 1), "e": 0, "z": self.kappa * Q(2159, 3072) * w * w}[self.name]
        return test(cap - self.price * b, 1, 1 + H) + test(cap, 1 + H, 2 - self.tau)

    def penalty(self, r, s, d, F):
        # Return (rs)^p times the extra charge for this pair of short inputs.
        rs = r * s
        v = d * d
        h = v * (v - rs) * (v - 4 * rs) / 4096 - rs**3 / 3072
        return (
            2 * self.price * ramp(r) * ramp(s) * rs ** (self.p - 3) * (rs**3 * F + self.kappa * h)
        )

    def correction(self, idx):
        base = super().correction(idx)
        if not self.energy or idx[1] >= 3:
            return base
        coords = [1 + (i + v) / 16 for i, v in zip(idx, [x, y, u])]
        q = A.from_dict({})
        for i, j, k in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
            if max(idx[i], idx[j]) >= 3:
                continue
            r, s, a = coords[i], coords[j], coords[k]
            d = 2 * (r + s - a)
            mid = 2 + Q(2 * idx[i] + 2 * idx[j] - 2 * idx[k] + 1, 16)
            F = apply(local_cos(mid), (d - mid) / H)
            q -= a**self.p * self.penalty(r, s, d, F)
        return base + self.fixed(q, self.d)

    def long(self):
        if not self.energy:
            super().long()
            return
        for active in (False, True):
            for charged in (False, True):
                hi = self.tau if charged else Q(1)
                lo = Q(0) if active else H
                if active:
                    hi = H
                r = 1 + lo + (hi - lo) * x
                s = 1 + hi * y
                a = 2 + (r + s - 2) * u
                b = 2 + (r + s - 2) * (2 - u)
                P = -self.angular(r, s, r + s - a, active or charged)
                if active:
                    d = 2 * (r + s - a)
                    P -= self.penalty(r, s, d, apply(outer_cos(), d))
                if charged:
                    P -= (
                        self.h
                        * (r * s) ** self.p
                        * ((1 - (a - 2) / self.tau) * (1 - (b - 2) / self.tau)) ** self.tail
                    )
                print("Long", active, charged, P.degrees(), flush=True)
                v = bernstein(P)
                if not charged:
                    print("Cells", cells(v))
                    continue

                def walk(t, l, h, depth=0):
                    if t.min() >= 0 or (l[0] + l[1]) * (2 - h[2]) >= self.tau:
                        return 1
                    require(depth < 105, "long box", l, h)
                    j = depth % 3
                    l1, h1 = l.copy(), h.copy()
                    l1[j] = h1[j] = (l[j] + h[j]) / 2
                    return sum(
                        walk(c.swapaxes(0, j), a, b, depth + 1)
                        for c, (a, b) in zip(split(t.swapaxes(0, j)), [(l, h1), (l1, h)])
                    )

                print("Cells", walk(v, [lo, Q(0), Q(0)], [hi, hi, Q(1)]))


def run(name):
    f = Path(__file__).with_name(name + ".json")
    m = Functional(json.loads(f.read_text()))
    require(name == m.name)
    m.radial()
    m.long()
    m.triangles()
    print("PASS", name)


if __name__ == "__main__":
    for name in sys.argv[1:] or ["n", "r", "e", "z"]:
        run(name)
