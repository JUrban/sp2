"""Covolume with one short line. Exact rational and integer checks."""

from pathlib import Path
import sys, json
from itertools import combinations_with_replacement

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from core import (
    X,
    Y,
    Z,
    Q,
    basis,
    taper,
    constant,
    bilinear,
    zonal,
    poly,
    upper_series,
    comb,
    fac,
    PI,
    N,
    ints,
    nonnegative,
    positive_matrix,
    fourier,
)
from verify import Forms, bern, certify, split


def laguerre(v, m):
    """Polynomial and transform in the normalized degree basis."""
    p = constant(1)
    q = constant(0)
    a = b = constant(0)
    for i, c in enumerate(v):
        a += c * p
        b += (-1) ** i * c * p
        p, q = (((2 * i + m - X) * p - i * q) / (m + i)).reduce(), p
    return a.reduce(), b.reduce()


class Line(Forms):
    def __init__(self, fn):
        c = json.loads(Path(fn).read_text())
        self.level = Q(c["level"])
        assert self.level in (Q(1, 2), Q(8, 15))
        self.k = k = c["k"]
        self.p = p = c["p"]
        self.d = d = c["d"]
        self.scale = c["scale"]
        self.b = c["b"]
        self.e = c["exception"]
        self.z = z = c["z"]
        self.t = t = c["axial"]
        self.G = G = c["G"]
        ints([k, p, d, self.scale, self.b, self.e])
        assert 2 <= k <= 15 and 1 <= p <= 15 and 5 <= d <= 100 and self.scale > 0
        assert min(self.b, self.e) >= 0
        ints(z)
        ints(t)
        assert len(z) == d + 1 and len(t) == d and len(G) == p + 1
        for g in G:
            assert len(g) == k + 1 and all(len(r) == k + 1 for r in g)
            positive_matrix(g)
        self.A = [[r[1:] for r in g[1:]] for g in G]
        P, PP = fourier(z)
        R, RR = laguerre(t, 10)
        D = [Q(v) for v in z]
        for j, x in enumerate(t):
            for i in range(j + 2):
                D[i] += x * Q(comb(i + 7, 7) * (8 if i <= j else -j - 1), 256 * comb(j + 9, 9))
        D0, D1 = laguerre(D, 8)
        assert not (D0 - P - X * R / 256).reduce().a
        self.ray = [D1 + X * RR / 256, D1 - X * RR * Q(15, 256), -P, -R]
        self.H = [(2 * N * P(16 * X)).reduce(), (2 * N * X * R(16 * X)).reduce()]
        self.rad_deg = 17
        self.c = P(0) + Q(sum(g[0][0] for g in G), 2 * N) + self.b + Q(self.e, N)
        self.q = D1(0)

    def block(self, i):
        assert i == 0
        return self.A

    def scalar(self):
        assert self.c > 0 and self.q > 0
        bound = (PI / 2) ** 8 * self.q / self.c
        assert self.level * bound**2 > Q("12.92165" if self.level == Q(8, 15) else "12.67543") ** 2
        floor = 0
        for d in range(10, -11, -1):
            while (floor + Q(10) ** d) ** 2 < self.level * bound**2:
                floor += Q(10) ** d
        print("Level", self.level, "volume exceeds", floor, flush=True)
        for i, F in enumerate(self.ray):
            print("Ray", i, nonnegative(F, 32 if i >= 2 else 0), flush=True)

    def cases(self):
        return [
            (1, 1 / self.level, (X - 1) * Y / (1 - self.level), X, self.b),
            (1 / self.level, 2, Y, constant(1), self.b),
            (1, 2, constant(1), constant(1), self.e),
        ]

    def diagonal(self, fine=False):
        k, p = self.k, self.p
        v = [taper(X) * t for t in basis(X, k)]
        D = sum(bilinear(g, v, v) for g in self.A) / 2
        axis = []
        for j, g in enumerate(self.G):
            H = zonal(2 * j)
            axis.append((sum(x * y for x, y in zip(g[0][1:], v)), H))
        # Multiply the inequality by exp(8s), using both rational endpoints.
        deg = 94
        E = poly([Q(8**j, fac(j)) for j in range(deg)])
        rem = Q(16**deg, fac(deg)) / (1 - Q(16, deg + 1))
        count = 0
        for a, b, u, w, h in self.cases():
            if a == b:
                continue
            # q=u/w in each part. Clear w^p.
            T = (D - h) * w**p
            for j, (A, F) in enumerate(axis):
                T += A * sum(F.at(2 * i) * u**i * w ** (p - i) for i in range(j + 1))
            R = self.H[0] * w**p + self.H[1] * u * w ** (p - 1)
            for U in [E, E + rem]:
                F = (R + T * U).reduce()
                h0 = a
                while h0 < b:
                    h1 = min(b, h0 + Q(1, 16 if fine else 8))
                    box = ((h0, h1), (0, 1), (0, 1))
                    norm = 2 ** int(12 * h1 - 8)
                    A = bern(F, box, self.scale * norm)
                    count += certify(A, box)
                    h0 = h1
            print("Diagonal", a, b, count, flush=True)
        return count


def run(fn, fine=False, mode="all"):
    x = Line(fn)
    if mode == "all":
        x.scalar()
        x.diagonal(fine)
    if mode in ("all", "pair"):
        P = x.angle(0, True)
        n = 6 if fine else 4
        count = 0
        for a, b in combinations_with_replacement(range(n), 2):
            box = tuple((1 + Q(i, n), 1 + Q(i + 1, n)) for i in [a, b]) + ((0, 1),)
            count += certify(bern(P, box, x.scale), box)
            print("Pairs", a, b, count, flush=True)
    if mode in ("all", "triangle"):
        count = 0
        if fine:
            x.rad_deg = 19
        for j, t in enumerate(combinations_with_replacement(range(8), 3)):
            box = tuple((1 + Q(i, 8), 1 + Q(i + 1, 8)) for i in t)
            P = x.cyclic(0, t)
            c = bern(P, box, x.scale)
            if fine:
                a, b = split(c, j % 3)
                for k, v in enumerate([a, b]):
                    ax = j % 3
                    r, s = box[ax]
                    u = (r + s) / 2
                    count += certify(v, box[:ax] + (((u, s) if k else (r, u)),) + box[ax + 1 :], 1)
            else:
                count += certify(c, box)
            if j % 10 == 0 or j == 119:
                print("Triangles", j + 1, count, flush=True)
    print("Selected checks passed.")


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else "single.json", "--fine" in sys.argv)
