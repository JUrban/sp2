"""Independent check of the weight and projections by finite sums. No packages."""

from pathlib import Path
import sys
from fractions import Fraction as R

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "average"))
import account_cross as A
import projections_cross as G
from account_cross import D, at, invert, mul
from cross import lin, plus, scale, sign, zonal

new = scale(R(3, 172), mul(D.odd, [3, 1], [40, 1]))
star = scale(R(".75"), mul(D.odd, [R("2.83"), 1]))
perp = scale(R(1, 80), mul(lin([-2, -1, 1, 2]), [20, -11, -4]))


def price(poly, rate):
    for line in [[1], [-R("2.6"), -R("2.6")], [R("10.6"), R("5.3")]]:
        sign(plus(scale(rate, line), poly), -2, -1)


def contacts():
    price(scale(-1, star), R("3.34"))
    price(scale(-1, new), R("3.4"))
    price(perp, R(".8"))
    for data in D.costs + A.new:
        poly = D.shell(
            data, directory=A.here if data == A.new[0] else D.here, original=data == A.new[1]
        )
        price(poly, data[-1])
    print("Verified the piecewise linear charge")


def projections():
    c = invert(16, perp, 4)
    d = invert(16, star, 4)
    assert c[0] == R(".35") and sum(c) == -198 and max(c[1:]) <= 0
    assert min(c[i] + R(".08") * d[i] for i in [2, 4, 6]) >= 0
    assert [at(perp, x) for x in [-4, -2, -1, 0, 1, 2]] == [0, 0, 0, 1, 0, 0]
    sign(perp, -4, -2)
    roots = [R(i, 4) for i in [-9, -5, -1, 3, 7]]
    f = lin(roots)
    c = invert(15, f, R(15, 4))
    c = [t / c[0] for t in c]
    assert min(c) > 0 and all(at(f, k) == 0 for k in roots)
    a = list(map(R, "-1.527446 -10.927008 -.779799 16.389289 3.75864".split()))
    h = plus(*(scale(u, zonal(15, j, 15, True)) for j, u in enumerate(a, 1)))
    sign(plus(h, [R("-.9999")]), -2, 0, True)
    loss = sum(w * w * (15 if j % 2 else 1) / c[j] for j, w in enumerate(a, 1))
    assert loss * (sum(c) - 1344) < 1344 * R(".9999") ** 2
    g = scale(R(1, 24), lin([0, -1, 1]))
    assert at(g, 3) == 1 and max(at(g, k) for k in range(-3, 2)) <= 0
    c = invert(15, g, 3)
    assert c[0] == c[2] == 0 and min(c[1::2]) > 0
    a = [-R(185, 204), R(14, 17)]
    h = plus(*(scale(y, zonal(15, j, 12, True)) for j, y in zip([1, 3], a)))
    sign(plus(h, [-1]), -3, -1)
    assert 12 * sum(y * y / z for y, z in zip(a, c[1::2])) == 143
    l = 1 + R(1, 10**13)
    assert R(".00031") * l * (1344 + 143) < 2160 * R(".0002135")
    assert R(".048") * l * (R(".29") * 4320 + 70) < 4320 * R(".015")
    for row in G.data[:3]:
        mu, loss = G.gram(row)
        assert G.N * mu > 8 and (G.N * mu - 8) ** 2 > G.N * 454 * loss
    print("Both projected sets, perpendicular contacts, endpoints and the cost 454 passed")


if __name__ == "__main__":
    contacts()
    projections()
