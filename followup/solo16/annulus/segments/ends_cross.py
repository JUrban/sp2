"""Independent check by testing edges at constant projection. Standard library only."""

import sys, json
from math import comb, isqrt
from pathlib import Path

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent / "twelve"))
from scalar import pi, B, F

sys.path.insert(0, str(root.parent / "six"))
from cross import mul, plus, scale, at, bern

table = json.loads((root.parent / "paired" / "lines.json").read_text())
assert table["n"] == 16 and table["denom"] == 10**12 and len(table["rows"]) == 97
rows = table["rows"]
assert all(len(row) == 4 for row in rows)


def positive(p, a, b):
    if min(bern(p, a, b)) >= 0:
        return 1
    assert min(at(p, a), at(p, b)) > 0 and b - a > F(1, 10**9)
    return positive(p, a, (a + b) / 2) + positive(p, (a + b) / 2, b)


def edges():
    for lo, ml, mr, c in [(10, 6, 6, 13000), (10, 8, 8, 420), (10, 10, 16, 20), (12, 12, 16, 3)]:
        n = 0
        for i in range(16 * (lo - 10), 96):
            s = 10 + F(i, 16)
            for m in set([ml, mr]):
                g = [F(c * 10**6)]
                t = [s + 4 - m, F(1)]
                for h, (a, b) in enumerate(zip(rows[i], rows[i + 1])):
                    g = plus(g, scale(F(-1, 64**h), mul([a, 16 * (b - a)], *([t] * (2 * h)))))
                n += positive(g, F(0), F(1, 16))
        if ml != mr:
            for i in range(16 * (lo - 10), 97):
                s = 10 + F(i, 16)
                val = plus(
                    [F(c * 10**6)],
                    *([[0] * (2 * h) + [F(-v, 64**h)] for h, v in enumerate(rows[i])]),
                )
                n += positive(val, s + 4 - mr, s + 4 - ml)
        print("Comparison with", c, "millionths on", n, "boundary intervals")


def lower(x):
    return F(isqrt((x.numerator * 10**24) // x.denominator), 10**12)


def area():
    for left, right, r, rate in [(10, 12, F(16, 5), 18), (12, 16, F(37, 10), 2)]:
        for i in range(256 * left, 256 * right):
            a = lower(F(i, 256))
            b = lower(F(i + 1, 256)) + F(1, 10**12)
            u = (2 - max((r - a) ** 2, (r - b) ** 2)) / (2 * b * r)
            v = (2 - max(F(0), r - b, a - r) ** 2) / (2 * a * r)
            assert 0 < u < v < 1
            q = F(0)
            p = F(1)
            for j in range(4):
                z = u if p > 0 else v
                q += 4 * p * z**j / ((2 * j + 15) * (2 * j + 17))
                p *= F(2 * j - 13, 4 * (j + 1))
            mean = 2**20 * lower(2) * r * a * u**8 * lower(u) * q * B / (pi[1] * comb(14, 7))
            assert mean > F(rate, 10**9)
        print("Verified cap comparison", left, right)


def totals():
    base = F(".00031")
    angle = F("7.83")
    ell = F(".00027")
    k = (480 * ell - 1) / 72
    edge = F(".013") * 132000 + 2 * F(".00042") * 1210000 + 3 * F(20000, 18) + 1500
    inc = 8 * F(".55") * F("6.6") * 41
    assert (2 * edge + inc) * (1 + F(1, 10**13)) < 4 * 4320
    assert (2048 - 2300) * k + 30 * (1 + 64 * k + 406 * ell) < F("13.2")
    assert 4320 * (132000 * ell - 4320 * k) < 10**11
    # Analytic budget after replacing the deficit by twice itself up to 2160,
    # then using that the paired deficit is never above 4320.
    for d in [1, 2, 30, 31, 2160, 4320]:
        u = min(d, 4320 - d)
        local = F("13.2") if d == 1 else F("33.65") + d * (F(".006") * d - F(".90")) + F("2.65") * u
        val = local + base * (20000 if d <= 30 else 1210000) + angle * (d + u) + 4 * u
        assert val < (F(368, 9) + F(".5")) * d
    print("Endpoint rate and convexity bounds passed")
    # Full contact set with a marked line. Second, fourth and sixth moments on one per line.
    for num in range(0, 2161, 512):
        A = [
            F(120) - F(350, 512) * num,
            F(1680) - F(175, 512) * num,
            F(120) + F(14, 512) * num,
            F(240) - F(1, 512) * num,
        ]
        assert [
            sum(t * j ** (2 * i) for j, t in enumerate(A)) + F(num, 4**i) for i in range(4)
        ] == [2160, 540 * 8, 360 * 8**2, 360 * 8**3]
        assert not num or A[0] < 0
    print("Every positive multiple of 512 excluded")


if __name__ == "__main__":
    area()
    edges()
    totals()
