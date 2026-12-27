"""Exact rational and Arb checks for the short part of the reflection.
The Fourier bounds in the third column are checked separately.
"""

from pathlib import Path
from flint import fmpq as Q, fmpq_poly as P, arb as A, ctx
from math import comb
import json

ctx.prec = 150
root = Path(__file__).resolve().parent
rows = json.loads((root / "flow.json").read_text())
old = json.loads((root.parent / "coefficients.json").read_text())
assert old["a_1000"] == 965
W = [Q(i, 10000) for i in old["W_10000"]]
assert W[0] == 0 and min(W) >= 0
x = P([0, 1])
g = [P([1]), x]
for j in range(1, 7):
    g.append(((2 * j + 14) * x * g[-1] - j * g[-2]) / (14 + j))


def controls(p, a, b):
    f = p(a + (b - a) * x)
    d = max(0, p.degree())
    return [sum(f[j] * Q(comb(k, j), comb(d, j)) for j in range(k + 1)) for k in range(d + 1)]


def bounds(f, a, b, n=1):
    w = [q for i in range(n) for q in controls(f, a + (b - a) * i / n, a + (b - a) * (i + 1) / n)]
    return min(w), max(w)


def nonnegative(poly, a, b, dep=0):
    v = controls(poly, a, b)
    assert dep < 40 and v[0] > 0 and v[-1] > 0, (dep, a, b)
    if min(v) > 0:
        return 1
    return nonnegative(poly, a, (a + b) / 2, dep + 1) + nonnegative(poly, (a + b) / 2, b, dep + 1)


def energy():
    r = Q(3, 172) * (x + 3) * (x + 40) * x * (x * x - 1) * (x * x - 4)
    t = r(4 * x)
    b = [Q(0)] * 8
    for j in reversed(range(8)):
        b[j] = t[j] / g[j][j]
        t -= b[j] * g[j]
    assert not t and b[0] == 1
    v = Q(9128, 10000)
    assert v * v < Q(5, 6)
    wt = [0]
    for j in range(1, 8):
        d = comb(15 + j, 15) - comb(13 + j, 15)
        low = min(controls(g[j], v, 1))
        assert low > 0 and b[j] > 0
        wt.append(1 / (d * b[j] * low**2))
    return wt


def H(s):
    d = A(s).sqrt()
    return 2500000 * (-A("5.44") * d).exp() / (d**7 * d.sqrt())


def w(z):
    t = (z - A(".965")).max(0)
    y = A(0)
    for c in W[::-1]:
        y = y * t + c
    return y


def incoming(l, h, a, b, one=True):
    # l<= squared distance s <=h, a<= squared middle distance m <=b.
    # Projection increases with m, decreases with s. H(previous)/H(s) does the reverse.
    j2 = w(A(b + 12 - l) / (2 * A(2 * b + 8 - l).sqrt())) * H(2 * a + 8 - h)
    j1 = w(A(b + 4 - l) / (2 * A(b).sqrt())) * H(a) if one else A(0)
    return A(".5501") * (j1 + j2) / H(h)


def far(l, h, a, b, dep=0):
    if incoming(l, h, a, b) < A(".35"):
        return 1
    assert dep < 30, (l, h, a, b)
    if h - l > b - a:
        return far(l, (l + h) / 2, a, b, dep + 1) + far((l + h) / 2, h, a, b, dep + 1)
    return far(l, h, a, (a + b) / 2, dep + 1) + far(l, h, (a + b) / 2, b, dep + 1)


def budget(s):
    d = A(s).sqrt()
    r = A("3.45")
    a = (2 - (d - r) ** 2) / (2 * r * d)
    p = A(13) / 2
    total = A(0)
    c = A(1)
    for i in range(4):
        total += c * a**i / ((p + 1 + i) * (p + 2 + i))
        c *= -(p - i) / (2 * (i + 1))
    value = 2**20 * A(2).sqrt() / (A.pi() * comb(14, 7)) * d * r * a**8 * a.sqrt() * total
    assert value > 0
    return H(s) / value


def zbound(s, m, up=True):
    z = A(s + 4 - m) / (2 * A(s).sqrt())
    d = 10**9
    k = int(float(z) * d)
    k += 3 if up else -3
    a = Q(k, d)
    assert z < a if up else z > a
    return a


def test(row, wt):
    l, h = Q(row[0], 32), Q(row[1], 32)
    assert Q(12) <= l < h <= 16 and len(row) == 12
    ceil = Q(row[2], 1000)
    price = Q(row[3], 10**9)
    c = [Q(v, 10000) for v in row[4:]]
    p = sum(u * poly(x / 2) for u, poly in zip(c, g))
    err = sum(y * z * z for y, z in zip(wt, c))
    cnt = nonnegative(-p - Q(35, 100), Q(-2), zbound(h, 12))
    L = 256
    for j in range(L):
        a, b = l + (h - l) * j / L, l + (h - l) * (j + 1) / L
        v = budget(A(a).union(A(b)))
        assert v * c[0] < 400
        assert A(c[0] - ceil) > v * err / (4 * 4 * 4320), (
            l,
            h,
            c[0] - ceil,
            v * err / (4 * 4 * 4320),
        )
    for m in [12, 14]:
        top = bounds(p, zbound(l, m, False), zbound(h, m), 8)[1]
        for j in range(L):
            a, b = l + (h - l) * j / L, l + (h - l) * (j + 1) / L
            v = incoming(a, b, m, m, False)
            assert v < -top, (l, h, m, v, float(top))
    for m, v in [(4, 4000), (6, 950), (8, 180), (10, 24)]:
        lo, hi = bounds(p, zbound(l, m, False), zbound(h, m), 32)
        assert H(l) * max(-lo, hi) < Q(v, 10**6), (l, h, m, float(H(l) * max(-lo, hi)), v)
        if m == 10:
            upper = H(l if hi > 0 else h) * hi
            assert upper < price, (l, h, float(upper), float(price))
    return cnt


def totals():
    assert Q(55, 100) * Q(979, 1000) - Q(48, 100) > Q(5, 100)
    lam = 1 + Q(1, 10**13)
    assert lam * Q(55, 100) < Q(5501, 10000)
    high = Q(55, 100) ** 2 * 43 * 41 / (4 * Q(5, 100) * 4320)
    count = (Q(55, 100) * 41 + 400) / 4320
    low = Q(4320 * 4000 + 120000 * 950 + 1200000 * 180 + 6500000 * 24, 10**6)
    unpaired = lam * (Q(55, 100) * Q(66, 10) * 41 + low) * 19 / 4320
    assert high + count + 4 + unpaired < 8
    assert Q(23, 10**7) * 6500000 < 15
    assert Q(225, 10**8) + (lam - 1) * Q(24, 10**6) < Q(23, 10**7)
    assert Q(2465, 100) + Q(1, 100) + 8 + Q(15, 2) + 1 < Q(368, 9) + Q(71, 100)
    assert Q(303, 100) + Q(1, 100) + 8 + 15 + 1 < Q(368, 9) + Q(71, 100)
    print(
        "Combined cost per missing contact",
        high + count + 4 + unpaired,
        "plus under 15 per deficient center",
    )


if __name__ == "__main__":
    assert sorted(row[0] for row in rows) == [384] + sorted(row[1] for row in rows)[:-1]
    assert max(r[1] for r in rows) == 512
    print("Incoming for m >= 16 verified in", far(Q(12), Q(16), Q(16), Q(36)), "boxes")
    wt = energy()
    total = 0
    for j in range(0, len(rows), 2):
        a, b = rows[j : j + 2]
        assert a[0] >= 448 and a[1] + b[0] == a[0] + b[1] == 896 and a[3] + b[3] <= 4500
        total += test(a, wt) + test(b, wt)
    print(len(rows), "rows verified with", total, "Bernstein intervals")
    totals()
    print("Angular comparisons passed")
