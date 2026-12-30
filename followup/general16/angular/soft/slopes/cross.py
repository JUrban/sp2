"""Independent check by interpolation using only standard Python."""

from pathlib import Path
from fractions import Fraction as Q
import runpy

root = Path(__file__).resolve().parent
proof = runpy.run_path(str(root.parent / "full/independent.py"))
P, T, coeff, show = (proof[k] for k in ("P", "T", "coeff", "show"))


def data():
    R = []
    for row in (root / "radial.txt").read_text().splitlines():
        a, b, c, d, e, f = map(int, row.split())
        assert a == 10**11 and a * d > b * b
        assert a * (d * f - e * e) + 2 * b * c * e > b * b * f + c * c * d
        R.append((b, c, d, e, f))
    assert len(R) == 8
    return R


M = data()


def value(v, w, s):
    t = T(4 + v / 20, 4 + w / 20, s)

    def row(b, c, d, e, f):
        return 1 + Q(
            b * (v + w) + c * (v * v + w * w) + v * w * (d + e * (v + w) + f * v * w), 10**11
        )

    return sum(k * z * row(*r) for k, z, r in zip(t, coeff, M))


def diagonal(v):
    u = 1 + (M[0][0] * v + M[0][1] * v * v) / 10**11
    return (2 * u - value(v, v, Q(0)) - v / 2000) * (1 + v / 80) ** 5 - (1 - v / 40) * (1 - v / 80)


def chord(v, w, z):
    d = 4 + (12 + (v + w) / 10) * z
    return P(d) - value(v, w, d) - (v + w) / 200000000


if __name__ == "__main__":
    assert __debug__
    for j in range(8):
        assert value(Q(0), Q(0), Q(j)) == P(j)
    print("Zonal coefficients", *coeff)
    show((17,), diagonal, "diagonal")
    show((10, 10, 8), chord, "chord")
