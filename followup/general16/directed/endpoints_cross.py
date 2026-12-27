"""Independent exact endpoint check in closest square and signed projection."""

import json, sys
from fractions import Fraction as F
from pathlib import Path
from math import comb, isqrt
from functools import cache

home = Path(__file__).resolve().parent
ann = home.parents[1] / "solo16/annulus"
sys.path.insert(0, str(ann / "wide"))
import ends_cross as e
from cross import zonal, sign, bern, scale, at, plus
from scalar import up

A = json.loads((home / "angular.json").read_text())
assert len(A["rows"]) == len(A["odd"]) == 193 and A["n"] == 16 and A["denom"] == 10**17
E = json.loads((home / "ends.json").read_text())
band = 10**17
epsilon = 10**13


def caps():
    total = F(sum(a[2] for a in E["prices"]), 100000)
    assert all(0 <= r and w > 0 for k, r, w in E["prices"])
    pol = {}
    for s in (4, 6, 8, 10):
        c, d = E["aux"][str(s)]
        assert len(c) == len(d) and min(c) >= 0 and c[0] == 10000
        assert all(t or not v for t, v in zip(c, d))
        if s == 8:
            assert sum(c) < 1115000 * 10000
        p = plus(*(scale(u, zonal(16, j, 1)) for j, u in enumerate(c)))
        sign(scale(-1, p), -1, 1 - F(47, 8 * s), True)
        assert all(at(p, 1 - F(t, s)) < 0 for t in (2, 3, 4, 5))
        v = plus(*(scale(u, zonal(16, j, 16 * s, True)) for j, u in enumerate(d)))
        rad = F(isqrt(16 * s * 10**24) + 1, 10**12)
        sign(v, -rad, s - F(31, 4), True)
        assert all(at(v, s - j) > 0 for j in (0, 2, 4, 6))
        if s == 4:
            assert at(v, 8) > 0
        norm = sum(
            F(t * t * 10000 * (16 * s) ** (i % 2), a) for i, (a, t) in enumerate(zip(c, d)) if a
        )
        top = 1 + isqrt(norm.numerator // norm.denominator)
        assert top * top > norm
        total += F(sum(c) * (d[0] + top), 10000 * band * 8640)
        pol[s] = v
    assert total < F(".162")
    print(
        "Combined cost below",
        up(total.numerator * 10**8, total.denominator),
        "hundred-millionths",
        flush=True,
    )
    return pol


@cache
def payments(lo, hi, n, r):
    if not r:
        return max(0, (2 * n - hi) * 4320 * band // (200000 * n))
    if lo <= 0:
        return 0
    x, y = F(lo, n), F(hi, n)
    # e.area is scaled by 2160 and its own units.
    return int(e.area(x, y, F(r, 4)) * (2 * band) / (100000 * e.units))


@cache
def conversion(a, b, n):
    # Bernstein coefficients for powers of t/8, scaled by a common denominator.
    return tuple(
        tuple(
            sum(
                comb(j, h) * a ** (j - h) * (b - a) ** h * comb(i, h) * (105 // comb(7, h))
                for h in range(min(i, j) + 1)
            )
            * (8 * n) ** (7 - j)
            for j in range(8)
        )
        for i in range(8)
    )


@cache
def knot(i, a, b, n, even, odd):
    co = []
    for p, r in zip(A["rows"][i], A["odd"][i], strict=True):
        co.extend([even * p, odd * r])
    v = max(sum(x * y for x, y in zip(row, co, strict=True)) for row in conversion(a, b, n))
    return up(v, 105 * (8 * n) ** 7)


def upper(lo, hi, a, b, n, even, odd):
    if lo > 22 * n or 4 * hi < 47 * n:
        return 0
    opt = [0] if up(lo, 2 * n) <= hi // (2 * n) or hi >= 22 * n else []
    l = max(28 * n, 16 * (lo - 10 * n))
    h = min(192 * n, 16 * (hi - 10 * n))

    def get(i):
        return knot(i, a, b, n, even, odd)

    opt.extend(get(i) for i in range(up(l, n), h // n + 1))
    for j in (l, h):
        i, r = divmod(j, n)
        if r:
            opt.append(up((n - r) * get(i) + r * get(i + 1), n))
    z = max(opt)
    return z + up(abs(z), epsilon)


@cache
def rebate(s, l, h, n):
    p = min(bern(poly[s], F(l, n), F(h, n)))
    return p.numerator // p.denominator


def box(a, b, l, h, n, m, depth=0):
    # a/n to b/n is the range of closest squares. t ranges from l/n to h/n.
    # Next square = a+4-t. The omitted endpoint has square a+4+t.
    if l > 4 * n or (h < 0 and h * h > 16 * b * n):
        return 0
    c, d = a + 4 * n - h, b + 4 * n - l
    if 4 * d < 47 * n:
        return 0
    if m and 4 * (b + 4 * n + h) < 47 * n:
        return 0
    price = (
        upper(c, d, 8 * n - h, 8 * n - l, n, 1, 0)
        if m
        else max(
            upper(c, d, 8 * n - h, 8 * n - l, n, 2, 0), upper(c, d, 8 * n - h, 8 * n - l, n, 1, 1)
        )
    )
    if m:
        price += upper(a + 4 * n + l, b + 4 * n + h, 8 * n + l, 8 * n + h, n, 0, 1)
    if a >= 11 * n:
        price += upper(a, b, l, h, n, 1, 1 - m)
    if price <= 0:
        return 1
    if not m and a < 11 * n:
        assert a == b
        price -= rebate(a // n, l, h, n)
        if price <= 0:
            return 1
    for j, r, w in E["prices"]:
        k = j - 4 * m
        lo = 4 * a + k * k * n - max(k * h, k * l)
        hi = 4 * b + k * k * n - min(k * h, k * l)
        price -= w * payments(lo, hi, 4 * n, r)
        if price <= 0:
            return 1
    assert depth < 28, (a, b, l, h, n, m, price)
    if h - l >= b - a:
        return box(2 * a, 2 * b, 2 * l, l + h, 2 * n, m, depth + 1) + box(
            2 * a, 2 * b, l + h, 2 * h, 2 * n, m, depth + 1
        )
    return box(2 * a, a + b, 2 * l, 2 * h, 2 * n, m, depth + 1) + box(
        a + b, 2 * b, 2 * l, 2 * h, 2 * n, m, depth + 1
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    poly = caps()
    for m in (1, 0):
        starts = [(4 * j, 4 * j) for j in range(4 + 4 * m, 11, 2)] + [
            (j, j + 1) for j in range(47, 88)
        ]
        pieces = sum(
            box(a, b, l, l + 1, 4, m) for a, b in starts for l in range(-16 if m else -76, 16)
        )
        print("Case", m, "passed on", pieces, "pieces", flush=True)
