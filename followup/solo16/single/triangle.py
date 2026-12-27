"""Single cyclic estimate. Run the exact matrix, pair and triangle tests."""

import json, sys
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "rounding"))
from weighted import Functional, N, X, Q, LO, ramp, require, H


class Coupled(Functional):
    def score(self, obj):
        self.price = obj["price"]
        require(self.price == 3 * 10**11 and type(self.price) is int)
        require(self.p == 5 and self.k == 6 and self.e == 1 and self.tail == 2)
        require(self.tau == Q(29, 100) and self.F(0) > 0)
        self.energy = True
        self.kappa = 6000
        self.degree_floor = self.p + 15
        cap = N * (self.f(0) + self.C) + Q(self.G[0][0][0], 2)

        def upper(D):
            return (cap - N * (LO / 2) ** 8 * self.F(0) / D) / self.price + Q(3, 2) * 2360**2

        for vol, limit in [(Q(398, 25), -49000), (Q(16), 343328)]:
            v = upper(vol)
            print("Covolume", vol, "upper bound", int(v * 1000) + 1, "/ 1000", flush=True)
            require(v < limit)

    def inner(self, test, cap):
        w = ramp(X)
        value = w * (18015 * (X - 1) + 6000 * Q(2159, 3072) * w + Q(3, 2) * (w - 4720))
        return test(cap - self.price * value, 1, 1 + H) + test(cap, 1 + H, 2 - self.tau)

    def penalty(self, r, s, d, F):
        return super().penalty(r, s, d, F + Q(3, 2))


def main():
    m = Coupled(json.loads((here / "cyclic.json").read_text()))
    m.radial(ray_scale=20)
    m.long()
    m.triangles()
    print("Cyclic estimate PASS")


if __name__ == "__main__":
    main()
