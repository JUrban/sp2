"""At anchor length 3.201, a variance is negative under any correction
restricted to tetrahedra with all six edges shorter than 3.2.
"""

import itertools
import sys
from fractions import Fraction as Q
from math import comb
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "cyclic"))
from certificate import parameters
from plain import atan, unit


def to_ball(a):
    return unit * a.numerator / a.denominator


def clip(t):
    if t.b <= -unit.a:
        return -unit
    if t.a >= unit.a:
        return unit
    assert t.a >= -unit.a and t.b <= unit.a
    return t


def test():
    d, a, m, w = parameters()
    d = to_ball(d)
    m = list(map(to_ball, m))
    a = list(map(to_ball, a))

    def W(i, j, k):
        return 1 + to_ball(w[tuple(sorted((i, j, k)))])

    C = unit * 2**14 / (comb(14, 7) * (16 * atan(unit / 5) - 4 * atan(unit / 239)))
    C15 = to_ball(1 / (2 * sum(Q(comb(6, i) * (-1) ** i, 2 * i + 1) for i in range(7))))
    axis = unit * 3201 / 1000
    types = []
    for j, k, v in [(0, 0, -100), (0, 4, 1), (4, 0, 1)]:
        p = (axis**2 + a[j] ** 2 - a[k] ** 2) / (2 * axis)
        q = (a[j] ** 2 - p**2).sqrt()
        h = C * m[j] * m[k] * q**13 / (d * axis * (a[j] * a[k]) ** 14)
        types.append((j, k, v, p, q, h))
    mean = sum(v * h for _, _, v, _, _, h in types)
    var = sum(v * v * h for _, _, v, _, _, h in types)
    assert mean.a > 163 * unit.a and mean.b < 164 * unit.a
    for (j, k, v, p, q, h), (l, o, y, b, s, g) in itertools.product(types, repeat=2):

        def t(r, p=p, q=q, b=b, s=s):
            return clip(((p - b) ** 2 + q**2 + s**2 - r**2) / (2 * q * s))

        u = t(unit * 16 / 5)
        V = unit * (-1) / 2 + C15 * sum(
            (-1) ** i * comb(6, i) * u ** (2 * i + 1) / (2 * i + 1) for i in range(7)
        )
        for i, x in enumerate(a):
            V += C15 * m[i] * W(j, l, i) * W(k, o, i) * (1 - t(x) ** 2) ** 6 / (d * x**14 * q * s)
        var += v * y * h * g * V
    assert var.b < -155 * unit.a
    print("At length 3201/1000 the conditional mean lies in (163,164).")
    print("The proposed variance is below -155.")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run with assertions enabled")
    test()
