"""Check the signed 280 certificate by independent rational interpolation."""

from fractions import Fraction as Q
from functools import lru_cache
from math import comb
from pathlib import Path
import json
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1] / "response"))
import audit as a


def price(d):
    # At contact legs the variable z is (d-4)/2.
    z = (d - 4) / 2
    return -(1 + 23 * z / 4) * (1 - z) * (1 - z / 2) * (1 - z / 3) * (1 - z / 4) * (1 - z / 6) ** 2


def w(t):
    return (1 - t) ** 2 / (1 + t / 2) ** 3


def chord(i, x, y, u):
    d = 6 + 2 * i + 2 * u if i < 3 else 12 + (4 + 4 * (x + y)) * u
    L = ((1 - x) * (1 - y)) ** (2 + 2 * (i % 2))
    return L * (1 + x / 2) ** 3 * (1 + y / 2) ** 3 * price(d) - a.kernel(x, y, d) - (x + y) / 1000


def test_diag(t):
    return (280 - t / 4) * (1 + t / 2) ** 6 - a.kernel(t, t, Q(0))


@lru_cache(None)
def cyc(t, s, u):
    # Interpolate the cleared polynomial at singular boundaries by
    # zero forward differences. Work directly from triangle weights.
    if not t:
        return sum((-1) ** (j + 1) * comb(18, j) * cyc(Q(j, 17), s, u) for j in range(1, 19))
    if not s:
        return sum((-1) ** (j + 1) * comb(16, j) * cyc(t, Q(j, 15), u) for j in range(1, 17))
    x, y, z = 1 - t, 1 - t * s, 1 - t * s * u

    def term(v, r, h):
        return w(v) * w(r) * a.kernel(v, r, 4 + 2 * h) + (1 - h) ** 4 * a.q(v) * a.q(r)

    return (
        -(
            term(x, y, z)
            + term(z, x, y)
            + term(y, z, x)
            + w(x) * w(y) * (x + y + z * (1 - z)) / 1000
        )
        * (1 + z / 2) ** 3
        / (w(x) * w(y))
    )


def check():
    doc = json.loads((here / "data.json").read_text())
    scale = doc["scale"]
    assert scale == 10**11 and doc["m"] == 3
    c = [Q(232, 891), Q(27, 11), Q(1105, 81), Q(119, 3), Q(1139, 13), Q(3230, 33), Q(148580, 3861)]
    a.A = [[[Q(0)] * 4 for _ in range(4)]]
    for v, (k, b, d, e, f, g, h, i, j, l) in zip(c, doc["G"], strict=True):
        assert k == scale
        mat = [[k, b, d, e], [b, f, g, h], [d, g, i, j], [e, h, j, l]]
        a.positive(mat)
        a.A.append([[v * r / scale for r in row] for row in mat])
    a.m = 7
    a.mixed.cache_clear()
    assert all(price(Q(d)) == a.kernel(Q(0), Q(0), Q(d)) for d in range(17))
    print("positive blocks", len(a.A) - 1, "contact polynomial identity")
    a.show((13,), test_diag, "diagonal")
    for i in range(4):
        n = 14 if i == 3 else 10
        a.show((n, n, 7), lambda x, y, u: chord(i, x, y, u), f"range {i}")
    a.show((17, 15, 12), cyc, "cyclic")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
