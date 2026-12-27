"""Independent Bernstein checks of the spherical polynomials, with exact fractions."""

from fractions import Fraction as R
from pathlib import Path
import sys, json

home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parent / "six"))
from cross import zonal, invert, lin, scale, plus, at, sign


def verify():
    data = json.loads((home / "contacts.json").read_text())
    assert all(type(v) == int for row in data for v in row)
    y, z, a, b, c = [[R(t, 10**8) for t in row] for row in data]
    assert list(map(len, (y, z, a, b, c))) == [8, 5, 4, 4, 4]
    assert min(y + z + a + b) >= 0 and min(i * j - u * u for i, j, u in zip(a, b, c)) > 0
    d = R("1.945")
    assert R("5.3") * (2 - d) == R(".2915")

    def build(row):
        return plus(*(scale(q, zonal(15, j, 1)) for j, q in enumerate(row, 1)))

    P = plus(y[:1], *(scale(-v, zonal(16, j, 4)) for j, v in enumerate(y[1:], 1)))
    assert y[0] <= R(".011") and sum(y[1:]) <= 41
    assert min(at(P, i) for i in [-1, 0, 1, 2]) >= 0
    sign(P, -4, -2, True)
    sign(plus(P, [R("-10.6"), R("-5.3")]), -2, -d, True)
    f, g, h, j = map(build, [z, a, b, c])
    assert 1 + at(f, 1) < 500 and at(g, 1) * at(h, 1) < 1511
    assert R(".2915") * 499 < 146
    neg = plus([-1], scale(-1, f))

    def dot(i, t):
        return (4 * i - t * t) / (16 - t * t)

    sign(neg, -1, dot(-d, d), True)
    for k in (-1, 0, 1, 2):
        l = dot(k, R(2))
        u = dot(k, d)
        assert at(g, l) < 0
        sign(neg, l, u, True)
        sign(scale(-1, h), l, u, True)
    for i, edge in enumerate([".3212751", ".6516352"]):
        assert R(edge) > 0 and 3 * (16 - d * d) * R(edge) ** 2 < (2 * i + d) ** 2
        sign(plus([-1], scale(-1, j)), R(-1 - i, 3), -R(edge), True)
    assert 4 + 2 * (-d) < R(1, 3)
    assert 16 / (16 - d * d) > 2 - d / 2 and d * d / 3 > 2 - d / 2
    assert (d - 1) ** 2 / (16 - (1 + d) ** 2) > 1 - d / 2
    assert 8 / ((1 + d) ** 2 - 8) < 12
    F = scale(R(1, 96), lin([0, -1, 1, -2, -2]))
    S = scale(R(".75"), lin([0, -1, 1, -2, 2, R("-2.83")]))
    X, Y = invert(16, F, 4), invert(16, S, 4)
    assert X[0] == R(5, 72) and at(F, 4) == R("22.5") and at(F, 2) == 1
    assert min(Y) > 0 and min(X) > 0 and max(u / v for u, v in zip(X[1:], Y[1:])) <= R(".054")
    print("All contact tests verified")


if __name__ == "__main__":
    verify()
