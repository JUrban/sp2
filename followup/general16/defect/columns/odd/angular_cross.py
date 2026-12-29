"""Independent check of the angular comparisons with fractions and scaled integers."""

from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path
from functools import cache
import json, sys

here = Path(__file__).resolve().parent
ann = here.parents[3] / "solo16/annulus"
sys.path.insert(0, str(ann / "six"))
sys.path.insert(0, str(ann / "twelve"))
from cross import at, sign, zonal, plus, scale
from scalar import pi, B, H


def read(path):
    return json.loads(path.read_text())


record = read(here / "angular.json")
q = {
    i: list(map(lambda u: F(u, 10**14), r)) for i, r in zip((11, 13, 15), record["Q"], strict=True)
}
assert all(len(p) == 4 for p in q.values())


def low(s, u):
    return at(q[s], F(u**2, 64)) if s in q else 0


err = F(1, 10**16)


def root(x):
    return isqrt(x.numerator * 10**32 // x.denominator) * err


@cache
def area(l, h, rad, up=False):
    # Compute rigorous one-sided bounds using monotonicity of the area integral in its limit.
    r = F(rad, 100)
    a = root(l)
    b = root(h) + err
    assert a > 0
    z = (2 - max((a - r) ** 2, (b - r) ** 2)) / (2 * b * r)
    d = a
    if up:
        z = (2 - max(a - r, r - b, 0) ** 2) / (2 * a * r)
        d = b
    if z <= 0:
        return F(0)
    assert 0 < z < 1
    w = F(1)
    total = F(0)
    for k in range(7 if up else 6):
        total += w * 4 / ((2 * k + 15) * (2 * k + 17))
        w *= z * (2 * k - 13) / (4 * (k + 1))
    v = root(2 * z) + (err if up else 0)
    assert total > 0
    return 2**20 * v * B * r * d * z**8 * total / (pi[0 if up else 1] * 3432)


def radial():
    original = read(ann / "wide/lines.json")
    assert original["denom"] == 10**12 and original["n"] == 16
    moments = [F(1)]
    for j in range(6):
        moments.append(moments[-1] * (2 * j + 1) / (16 + 2 * j))

    def angular(s, row):
        # Orthogonal projection by spherical moments.
        c = [u * F(s, 4) ** j for j, u in enumerate(row)]
        v = sum(u * m for u, m in zip(c, moments))
        z = F(0)
        for k, r in zip((2, 4, 6), (F(765, 11), 680, F(15504, 11))):
            d = comb(k + 15, k) - comb(k + 13, k - 2)
            aux = zonal(16, k, 1)[::2]
            w = sum(a * b * moments[i + j] for i, a in enumerate(c) for j, b in enumerate(aux))
            z += d * w * w / (r * at(aux, F(4, 5)) ** 2)
        return v, z

    for s in q:
        raw = [F(x, 10**12) for x in original["rows"][(s - 10) * 16]]
        v, z = angular(s, q[s])
        a, b = angular(s, raw)
        left = area(s, s, 338)
        right = area(s, s, 338, True)
        assert v < 2200 * left and 0 < left < right
        diff = v - a + (b / right - z / left) / 103680
        assert diff > 0
        print("Radial upgrade", s, "at least", diff * 10**12 // 1, "trillionths")


def caps():
    for s in q:
        assert low(s, s) < F(17, 2000)
    for a, count, price, factor in [
        (6, read(ann / "segments/caps.json")[0], 80, 5000),
        (8, read(ann / "paired/count.json"), 98, 290),
    ]:
        raw = record[str(a)]
        assert len(raw) == len(count) and count[0] == 10000 and min(count) >= 0
        assert all(not x or y for x, y in zip(raw, count))
        c = [F(x, 10**7) for x in raw]
        pol = plus(*(scale(u, zonal(16, j, 4 * a, True)) for j, u in enumerate(c)))
        sign(pol, -(5 if a == 6 else 6), F(a - 12, 2), True)
        for s in [4, 6, 8, *range(10, 17)]:
            v = F(a + 4 - s, 2)
            assert at(pol, v) * factor > max(0, low(s, 8 - 2 * v)) * 10**6
        rest = F(4320 * 1000 * price * 10000, sum(count) * factor) - c[0]
        assert rest > 0 and rest**2 > sum(
            k * k * 10000 * (4 * a if j % 2 else 1) / y
            for j, (k, y) in enumerate(zip(c, count))
            if y
        )
        print("Shell", a, "passed")


co = read(ann / "coefficients.json")
w = co["W_10000"]
assert min(w) == w[0] == 0 and co["a_1000"] == 965


@cache
def high(t):
    return F(H(t)[1], B)


def line(a, x, y):
    # For each source maximize W at the larger projected angle, H at smaller distance.
    val = F(2, 10**12)
    if x == y:
        v = [low(a + 4 * j * j + j * x, 8 * j + x) for j in (-1, 0, 1)]
        if all(a + 4 * j * j + j * x not in q for j in (-1, 0, 1)):
            return True
        val += sum(v)
    else:
        assert a in (13, 15) and 0 <= x < y <= a - 12
        val += sum(k * F((x if k < 0 else y) ** 2, 64) ** j for j, k in enumerate(q[a]))
    for j in (-3, -2, -1, 1, 2, 3):
        v = x if j > 0 else y
        t = a + 4 * j * j + j * v
        if t < 16:
            assert x == y
            continue
        z = y if j > 0 else x
        arg = abs(8 * j + z) / (2 * root(a + 4 * j * j + j * z))
        val += F(275001, 10**10) * high(t) * at(w, max(0, arg - F(193, 200)))
    return val <= (F(31, 125000) if a == 8 else 0)


def full():
    for a in range(8, 16):
        for b in range(5):
            if a == 9 or a + 4 - b == 9:
                continue
            assert line(a, F(b), F(b))

    def divide(a, x, y, depth):
        if line(a, x, y):
            return 1
        assert depth > 0
        z = (x + y) / 2
        return divide(a, x, z, depth - 1) + divide(a, z, y, depth - 1)

    for a in (13, 15):
        print("Intervals for full sums", a, divide(a, F(0), F(a - 12), 28))


def pieces():
    for a in range(10, 16):
        budget = 4320 * area(a, a, 290) / 1000
        if a in q:
            # Cubic in the squared projection variable.
            sign(plus([15 * budget], scale(-1, q[a])), 0, F(1, 4), True)
        for b in q:
            u = a + 4 - b
            if abs(u) <= 4:
                p = max(0, low(a, u))
                v = max(0, low(b, b + 4 - a))
                assert p + v < 15 * budget and p + 2 * v < 28 * budget

    def far(a, l, h, dep=0):
        u = F((a + 4 - h) ** 2, 64)
        v = F((a + 4 - l) ** 2, 64)
        if 4 * u > a:
            return 0
        # Range via the Taylor expansion of the cubic at the midpoint.
        c = (u + v) / 2
        d = (v - u) / 2
        upper = at(q[a], c) + sum(
            abs(sum(k * comb(j, i) * c ** (j - i) for j, k in enumerate(q[a]) if j >= i)) * d**i
            for i in [1, 2, 3]
        )
        cost = 28 * area(a, a, 290) + sum(
            k * area(l, h, r) for k, r in [(8, 155), (140, 230), (60, 245)]
        )
        if upper < 4320 * cost / 1000:
            return 1
        assert dep < 30
        mid = (l + h) / 2
        return far(a, l, mid, dep + 1) + far(a, mid, h, dep + 1)

    for a in q:
        print("Intervals for missing center", a, far(a, F(1), F(a)))
    price = (
        2 * F(".0085")
        + F(".08")
        + F("1.5") * F(".098")
        + F(".043")
        + F(".208")
        + F("2.75") * F("6.6") * 41 / 4320
    )
    assert (1 + F(1, 10**13)) * price < F(".68")
    print("Endpoint bound passed")


if __name__ == "__main__":
    assert __debug__
    radial()
    caps()
    full()
    pieces()
