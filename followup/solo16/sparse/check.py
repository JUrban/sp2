"""Cyclic sign verification for the larger search spaces."""

import sys, json
from pathlib import Path

here = Path(__file__).parent.resolve()
sys.path.insert(0, str(here.parent / "rounding"))
from weighted import Functional, require, Q, N, H, LO

KINDS = {
    "n": ("n", 0),
    "r": ("r", 0),
    "e": ("e", 0),
    "z": ("z", 3500),
    "k": ("z", 6000),
    "j": ("z", 2500),
    "h": ("h", 0),
}


class Extend(Functional):
    def score(self, obj):
        self.name = obj["goal"]
        self.price = obj["price"]
        self.energy = self.name in ("e", "z")
        self.kappa = obj["harm"]
        require(type(self.kappa) == int and type(self.price) == int and self.price > 0)
        require(self.F(0) > 0 and H < self.tau < 2 * H and self.tau == Q(29, 100))
        require(self.e == 1 and self.tail == 2 and 3 <= self.p <= 10)
        if self.energy:
            self.degree_floor = self.p + 15

    def fixed(self, P, d):
        self.L = 2**38
        return super().fixed(P, d)


from partner_check import X, Poly, cheb, comb, fac, interval, ray, radial
from tests16 import profile


def split_ray(p):
    return interval(p, 0, Q(1, 16)) + ray(p(Q(1, 16) + X))


class Shift(Extend):
    order = 16

    def fixed(self, P, d):
        self.L = 2**42
        return Functional.fixed(self, P, d)

    def score(self, obj):
        # J alone is used outside the short interval. The frequency test
        # concerns f=(P+M)/2 and g=(P-M)/2, not J.
        self.name = "h"
        require(obj["goal"] == "h")
        self.price = obj["price"]
        self.kappa = obj["harm"]
        self.energy = False
        self.gap = Q(obj["gap"])
        require(self.gap > 0 and self.tau == Q(29, 100))
        require(type(self.kappa) == int and type(self.price) == int and self.price > 0)
        require(self.e == 1 and self.tail == 2 and 3 <= self.p <= 10)
        require(all(type(v) == int for v in obj["plus"] + obj["minus"]))
        self.plus, self.plusF = radial(obj["plus"])
        self.minus, self.minusF = radial(obj["minus"])

    def radial(self):
        require((self.tau / (2 + self.tau)) ** 2 < Q(1, 16))
        R = (self.tau / (2 + self.tau)) ** 2
        n = int((16 - 16 * R) / (1 - 16 * R))
        require(n == 21)
        print(
            "Long rays",
            ray(-self.f(2 + self.tau + X)),
            split_ray((self.f - self.plus)(2 + X)),
            split_ray((self.f - self.minus)(2 + X)),
        )
        require(self.plusF(0) + self.minusF(0) > 0)
        print(
            "Frequency rays",
            ray((self.plusF + self.minusF)(11 * X)),
            ray((self.plusF - self.minusF)(LO**2 * self.gap / 16 + 11 * X)),
        )
        V = [v * (2 - X) for v in cheb(2 * X - 3, self.k)]
        D = sum(a * v for a, v in zip(self.G[0][0][1:], V))
        for block in self.G:
            D += (
                sum(
                    block[-self.k + i][-self.k + j] * a * b
                    for i, a in enumerate(V)
                    for j, b in enumerate(V)
                )
                / 2
            )
        E = Poly([Q((-8) ** i, fac(i)) for i in range(154)])

        def test(cap, l, r, F):
            return sum(interval(cap - 2 * N * q * F, l, r) for q in (E, E - E[153] * X**153))

        T = self.tau
        W = profile(1 + (X - 2) / T, self.c)
        tr = test(self.w0 * (1 - (X - 2) / T) ** 2, 2, 2 + T, self.f)
        for i, F in enumerate([self.plus, self.minus]):
            tr += test(self.C - D + 2 * i * self.price * (1 - (X - 1) / H), 1, 1 + H, F)
            tr += test(self.C - D, 1 + H, 2 - T, F)
            for m in range(1 + n):
                require(self.C + comb(m, 2) * self.h >= m * self.w0)
                tr += test(self.C + comb(m, 2) * self.h - D - m * W, 2 - T, 2, F)
        print("Radial cells", tr)


def run(label):
    obj = json.loads((here / (label + ".json")).read_text())
    m = (Shift if label == "h" else Extend)(obj)
    require((m.name, m.kappa) == KINDS[label])
    print(
        "Record", label, "degree", len(obj["z"]) - 1, "p", m.p, "k", m.k, "harmonic weight", m.kappa
    )
    m.radial()
    m.long()
    m.triangles()
    print("PASS", label)


if __name__ == "__main__":
    for s in sys.argv[1:] or list("nrezh"):
        run(s)
