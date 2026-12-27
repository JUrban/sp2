"""Rational comparisons for the symplectic rank argument."""

from pathlib import Path
import sys, json

here = Path(__file__).parent.resolve()
sys.path.insert(0, str(here.parent / "rounding"))
from projection import Q, LO, HI, fac, require, Poly, X, interval, moment, expand, al, P, H, data

D = Q(1611, 100)
n = 2107
R = 7
h = Q(2, 7)
U = Q(5, 8)
k = Q(49, 16)
ecc = 278000
cap = 389000


def scores():
    for name, target in zip("nrezh", [-n, R, ecc - 110, cap - 110, -1220]):
        v = json.loads((here / (name + ".json")).read_text())
        require(v["scale"] == 10**14)
        if name == "h":
            require(Q(v["gap"]) == U)

        def spec(a):
            return sum(a[::2]) - sum(a[1::2])

        z = v["plus" if name == "h" else "z"]
        a = spec(z)
        if name == "h":
            a = Q(a + spec(v["minus"]), 2)
        require(a > 0)
        b = (65535 * (sum(z) + v["b"][0] - (LO / 2) ** 8 * a / D) + Q(v["G"][0][0][0], 2)) / v[
            "price"
        ]
        require(b < target, name, b)
        print(name, "strict upper bound", target)
    require(32 * HI**2 * Q(3, 64) * R < 110)
    require(D**2 < 512)


# e, A and codimension-two moment lower bounds
def lower(z):
    if z <= Q(39, 5):
        return 695 - 30 * z
    return 461 - 114 * (z - Q(39, 5))


def comparison():
    # m is the exceptional mass bound before symplectic rank elimination.
    ends = [Q(0), Q(141, 25), Q(39, 5), Q(53, 5)]
    require(3500 * ends[-1] ** 2 > cap)
    for i, (l, r) in enumerate(zip(ends, ends[1:])):
        e = lower(l) + (X - l) * Q(lower(r) - lower(l), r - l)
        require(e(r) > 0 and e(l) > 0)
        E = ecc if not i else cap - 3500 * X**2
        m = E + e * Q(9 * R, 2)
        for t in (610, 840 - Q(177, 4) * X - k * R, 1170 - 48 * X - 224):
            interval(e * t - m, l, r)
        print("Comparison", l, r, lower(l), lower(r))
    require(k * R > 14)
    require(2 * h + h * Q(3, 2) == 1 and 2 + Q(2, 8) == Q(3, 2) ** 2)
    a = (1 - 4 * X) ** 2 - 4 * h * h * (1 + X) * (1 - Q(9, 2) * X)
    require(a[2] > 0 and a[1] ** 2 < 4 * a[0] * a[2])
    require(Q(4, 3) < Q(9, 2) and 4 * k * h * h == 1)
    require(2 * h < 1 and 4 * (1 + H) * h * h < 1)


tests = [
    (h * h, Q(9, 100), 14, "0 19.69 -63.14 62.14"),
    (Q(9, 100), Q(18, 100), 19, "0 19.35 -57.65 43.83"),
    (Q(18, 100), Q(39, 100), 28, "0 16.2 -37.62 17.71"),
    (Q(39, 100), Q(55, 100), 33, "0 12.51 -24.46 8.71"),
    (Q(55, 100), U, 35, "0 10.76 -19.59 6.23"),
]


def projections():
    A = k * X * (1 - U * X) * (1 - X / 4)
    interval(1 - A, 0, 4)
    v = expand(A)
    require(n * v[0](1) > 840 and sum(w(1) ** 2 / a for w, a in zip(v[1:], al)) < Q(177, 4) ** 2)
    B = 4 * X - Q(8, 3) * X**2
    v = expand(B)
    # Three axes at 60 degrees, squared norms of averaged positive-degree harmonics.
    q = [(1 + 2 * P[j](1)) / 3 for j in (1, 2, 3)]
    require(n * v[0](1) > 1170 and sum(b * w(1) ** 2 / a for b, w, a in zip(q, v[1:], al)) < 48**2)
    print("Projection norms", q)
    c = Poly([Q((-1) ** j, fac(2 * j)) * (2 * LO) ** (2 * j) for j in range(25)])
    require(2 * HI * 2 < 13)
    for l, r, b, s in tests:
        f = data(s)
        # Negative intercept covers the absolute error of replacing pi.
        f -= Q(1, 10**11)
        require(b * b > 4 * HI**2 * r * R**2)
        print("Cosine", l, r, b, interval(1 - 4 * (HI - LO) - c - f, 0, 4 * r))
        for z in [Q(0), Q(39, 5), Q(53, 5)]:
            moment(f, l, r, z, lower(z) + b, n)


if __name__ == "__main__":
    scores()
    comparison()
    projections()
    print("All scalar comparisons passed.")
