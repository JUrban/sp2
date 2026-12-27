"""Independent check by testing edges at constant projection. Standard library only."""

import sys, json
from math import comb, isqrt
from functools import cache
from pathlib import Path

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent / "twelve"))
from scalar import pi, B, F

sys.path.insert(0, str(root.parent / "six"))
from cross import mul, plus, scale, at, bern

table = json.loads((root / "lines.json").read_text())
assert table["n"] == 16 and table["denom"] == 10**12 and len(table["rows"]) == 97
rows = table["rows"]
assert all(len(row) == 4 for row in rows)


sys.path.insert(0, str(root.parent / "paired"))
from lines_cross import upper as expand, units


def upper(pts, ids, L):
    return expand(pts, ids, L, table=rows)


def positive(p, a, b):
    if min(bern(p, a, b)) >= 0:
        return 1
    assert min(at(p, a), at(p, b)) > 0 and b - a > F(1, 10**9)
    return positive(p, a, (a + b) / 2) + positive(p, (a + b) / 2, b)


def edges():
    for lo, ml, mr, c in [(12, 4, 4, 4200), (10, 6, 6, 5000), (10, 8, 8, 290)]:
        n = 0
        for i in range(16 * (lo - 10), 96):
            s = 10 + F(i, 16)
            for m in set([ml, mr]):
                g = [F(c * 10**6)]
                t = [s + 4 - m, F(1)]
                for h, (a, b) in enumerate(zip(rows[i], rows[i + 1])):
                    g = plus(g, scale(F(-1, 64**h), mul([a, 16 * (b - a)], *([t] * (2 * h)))))
                n += positive(g, F(0), F(1, 16))
        print("Comparison with", c, "millionths on", n, "boundary intervals")


def lower(x):
    return F(isqrt((x.numerator * 10**24) // x.denominator), 10**12)


@cache
def area(l, h, r):
    a = lower(l)
    b = lower(h) + F(1, 10**12)
    u = (2 - max((r - a) ** 2, (r - b) ** 2)) / (2 * b * r)
    v = (2 - max(F(0), r - b, a - r) ** 2) / (2 * a * r)
    if u <= 0:
        return F(0)
    assert 0 < u < v < 1
    q = F(0)
    p = F(1)
    for j in range(4):
        z = u if p > 0 else v
        q += 4 * p * z**j / ((2 * j + 15) * (2 * j + 17))
        p *= F(2 * j - 13, 4 * (j + 1))
    if q <= 0:
        return F(0)
    return 2160 * units * 2**20 * lower(2) * r * a * u**8 * lower(u) * q * B / (pi[1] * comb(14, 7))


@cache
def on(l, h):
    return int(F(".50") * area(l, h, F("3.25")))


@cache
def off(l, h):
    return int(
        sum(F(c) * area(l, h, F(r)) for c, r in [(".011", "1.35"), (".41", "2.1"), (".38", "2.35")])
    )


def rect(a, b, l, h, L):
    # First variable is s, second is another squared distance m.
    return upper([(i, i + 4 * L - j) for i in [a, b] for j in [l, h]], [0], L)


def near():
    for k in range(160, 256):
        L = 64
        a, b = 4 * k, 4 * k + 4
        p = on(F(a, L), F(b, L))
        top = max(
            [0]
            + [
                upper([(i, j) for i in [a, b] for j in [u, u + 4]], [0], L)
                for u in range(0, 4 * L, 4)
            ]
        )
        bot = max([0] + [rect(j, j + 2, a, b, L) for j in range(a, 16 * L, 2)])
        assert top + 2 * bot < p and 100 * (top + bot) < 43 * p, (k, top, bot, p)
    print("Inside slopes on 96 closed slabs passed")


def far():
    def test(a, b, l, h, L, dep=0):
        if rect(a, b, l, h, L) < on(F(a, L), F(b, L)) + off(F(l, L), F(h, L)):
            return 1, dep
        assert dep < 30, (a, b, l, h, L)
        if b - a > h - l:
            u = test(2 * a, a + b, 2 * l, 2 * h, 2 * L, dep + 1)
            v = test(a + b, 2 * b, 2 * l, 2 * h, 2 * L, dep + 1)
        else:
            u = test(2 * a, 2 * b, 2 * l, l + h, 2 * L, dep + 1)
            v = test(2 * a, 2 * b, l + h, 2 * h, 2 * L, dep + 1)
        return u[0] + v[0], max(u[1], v[1])

    boxes = [
        test(a, a + 5, max(l, 108), min(l + 40, a + 5), 80)
        for a in range(800, 1280, 5)
        for l in range(80, a + 5, 40)
    ]
    print(
        "Outside slopes on",
        sum(x for x, _ in boxes),
        "rectangles through depth",
        max(y for _, y in boxes),
    )


if __name__ == "__main__":
    edges()
    near()
    far()
