"""Independent check of the geometric transfer with integer and rational arithmetic.
Use coordinates of the old center for the two-variable term.
"""

import json, sys
from pathlib import Path
from math import comb, isqrt
from functools import lru_cache

from scalar import F, B, pi, root, downscaled, H, gegen

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
from cross import add, mul, scale, shift, at, average, sturmpositive

orig = json.loads((here.parent / "coefficients.json").read_text())
knee = F(orig["a_1000"], 1000)
w = [F(i, 10000) for i in orig["W_10000"]]
assert min(w) >= 0 and w[0] == 0
rate = F(5501, 10000)


@lru_cache(maxsize=60000)
def envelope(q):
    l, r = H(q)
    return F(l, B), F(r, B)


@lru_cache(maxsize=60000)
def sqrt_lower(s):
    return F(isqrt((s.numerator * 10**24) // s.denominator), 10**12)


def sqrt_upper(s):
    return sqrt_lower(s) + F(1, 10**12)


def accept(s, t, q, r):
    # Current vector y=(u/2, ...) and step (2,0), for q<=u<=r and s<=|y|^2<=t.
    if t + 4 - 2 * q < 16:
        return True
    cost = 0
    for j in (1, 2):
        # The older vector is y-(2j,0). Its old step is (-2,0).
        low = max(s + 4 * j * j - 2 * j * r, F(16))
        projection = (4 * j - q) / sqrt_lower(low)
        if projection > knee:
            cost += at(w, projection - knee) * envelope(low)[1]
    return cost * rate < envelope(t)[0] * F(35, 100)


def far():
    # m>=16 gives u<=(squared length-12)/2<=2
    todo = [(F(12), F(16), F(-8), F(2), 0)]
    count = 0
    while todo:
        s, t, q, r, j = todo.pop()
        assert j < 70
        if accept(s, t, q, r):
            count += 1
        elif t - s > 3 * (r - q):
            m = (s + t) / 2
            todo.extend([(s, m, q, r, j + 1), (m, t, q, r, j + 1)])
        else:
            m = (q + r) / 2
            todo.extend([(s, t, q, m, j + 1), (s, t, m, r, j + 1)])
    print("Cartesian coordinates,", count, "boxes with middle squared distance >= 16")


def shape():
    d = [F(1)]
    for i in (-3, -40, -2, -1, 0, 1, 2):
        d = mul(d, [-i, 4])
    wt = [0]
    for j in range(1, 8):
        v = gegen(j)
        r = shift(v, F(".9128"))
        assert F(".9128") ** 2 < F(5, 6) and min(r) > 0
        area = comb(15 + j, 15) - comb(13 + j, 15)
        b = average(mul(d, v)) * area / average(d)
        assert b > 0
        wt.append(1 / (b * area * r[0] ** 2))
    return wt


def radial(s, t):
    # Enclose a=(2-(R-d)^2)/(2Rd). Use a uniform cubic lower bound.
    a, b = sqrt_lower(s), sqrt_upper(t)
    R = F(69, 20)
    assert a >= R
    u = (2 - (R - b) ** 2) / (2 * R * b)
    v = (2 - (R - a) ** 2) / (2 * R * a)
    assert u > 0 and v < 1
    m = F(13, 2)
    c = F(1)
    poly = 0
    for i in range(4):
        poly += c * (u if c > 0 else v) ** i / ((m + i + 1) * (m + i + 2))
        c *= (i - m) / (2 * (i + 1))
    value = (
        2**20 * sqrt_lower(2) * R * a * u**8 * sqrt_lower(u) * poly / (F(pi[1], B) * comb(14, 7))
    )
    assert value > 0
    return envelope(s)[1] / value


def zbox(l, r, m):
    def div(s):
        return [(s + 4 - m) / (2 * d) for d in (sqrt_lower(s), sqrt_upper(s))]

    return min(div(l)), max(div(r))


def checkrow(record, weights):
    l, r, f, g, *row = record
    assert len(row) == 8 and 384 <= l < r <= 512
    l, r = F(l, 32), F(r, 32)
    c = [F(i, 10000) for i in row]
    price = F(f, 1000)
    assert c[0] > price
    penalty = sum(t * i * i for t, i in zip(weights, c))
    p = add(*(scale(gegen(j), u) for j, u in enumerate(c)))
    p = [v / 2**j for j, v in enumerate(p)]
    sturmpositive(add([F(-35, 100)], scale(p, -1)), F(-2), zbox(l, r, 12)[1])
    E = 0
    incoming = {12: 0, 14: 0}
    count = 128
    for i in range(count):
        a, b = l + (r - l) * i / count, l + (r - l) * (i + 1) / count
        E = max(E, radial(a, b))
        for m in incoming:
            # At the intermediate site m the first coordinate equals (s+4-m)/4.
            # The previous origin was (4,0). Its old step is (-2,0).
            prev = 2 * m + 8 - b
            t = (8 - (a + 4 - m) / 2) / sqrt_lower(prev)
            val = at(w, max(0, t - knee)) * envelope(prev)[1] / envelope(b)[0]
            incoming[m] = max(incoming[m], val * rate)
    assert E * c[0] < 400 and penalty * E < 16 * 4320 * (c[0] - price)
    for m in incoming:
        sturmpositive(add([-incoming[m]], scale(p, -1)), *zbox(l, r, m))
    for m, cost in [(4, 4000), (6, 950), (8, 180), (10, 24)]:
        cap = F(cost, 10**6) / envelope(l)[1]
        for j in (1, -1):
            sturmpositive(add([cap], scale(p, j)), *zbox(l, r, m))
    for v in [envelope(l)[1], envelope(r)[0]]:
        sturmpositive(add([F(g, 10**9)], scale(p, -v)), *zbox(l, r, 10))


def run():
    far()
    weights = shape()
    rows = sorted(json.loads((here / "flow.json").read_text()))
    pos = 384
    for i, r in enumerate(rows):
        v = rows[-i - 1]
        assert pos == r[0] and r[1] + v[0] == 896 and r[3] + v[3] <= 4500
        pos = r[1]
        checkrow(r, weights)
    assert pos == 512
    print(len(rows), "rows checked by Sturm and rational bounds")
    lam = 1 + F(1, 10**13)
    assert lam * F(".55") < rate
    assert F(".55") * F(".979") > F(".48") + F(".05")
    assert F(".55") ** 2 * 43 * 41 < 4 * F(".05") * 4320 * F(".62")
    assert F(".55") * 41 + 400 < F(".10") * 4320
    prices = sum(n * q for n, q in zip([4320, 120000, 1200000, 6500000], [4000, 950, 180, 24]))
    assert 19 * lam * (F(prices, 10**6) + F(".55") * 41 * F("6.6")) < F("2.88") * 4320
    assert F("3.6") + 4 < 8
    assert 6500000 * (F(4500, 2 * 10**9) + (lam - 1) * F(24, 10**6)) < 15
    for j in range(1, 4321):
        q = F("3.03") if j == 1 else F("24.65")
        assert (F(368, 9) + F(".71") - q - F(".01") - 8 - 1) * j > 15
    print("Final comparison passed for all integer deficits")


if __name__ == "__main__":
    run()
