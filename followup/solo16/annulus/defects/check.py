"""Bounds admitting 32 exceptional angles in each contact row. Exact primary checks."""

import sys, json
from pathlib import Path
from math import prod

home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parent / "segments"))
from local import Q, basis, reconstruct, x, sturm, Matrix
from verify import expansion, P

sys.path.insert(0, str(home.parent / "wide"))
from ends import check, tile

odd = x * (x * x - 1) * (x * x - 4)
W = x * odd
R = Q(3, 4) * (x + Q(283, 100)) * odd
b = expansion(R, 4)
lam = 1 + Q(1, 10**13)

# X, rho, A, B, positive-height price V, required moment per step.
# Scales 100, 1000, 100, 100, 1000, 10.
intervals = [
    (318, 6711, 257, 100, 2727, 6),
    (320, 6737, 253, 98, 2626, 13),
    (325, 6802, 245, 95, 2463, 44),
    (332, 6901, 234, 90, 2225, 142),
    (340, 7025, 220, 84, 1955, 378),
    (347, 7143, 206, 78, 1709, 756),
    (350, 7197, 200, 75, 1600, 981),
    (355, 7291, 190, 70, 1430, 1460),
    (360, 7390, 179, 66, 1287, 2120),
    (365, 7495, 168, 61, 1137, 2900),
    (380, 7844, 127, 43, 691, 4900),
]
# X, q, s, price for U, p, price per exceptional ordered pair.
# Scales 100, 100, 100, 1000, 1000, 10000.
prices = [
    (320, -89, 3688, 2434, 391, 146),
    (325, -90, 3365, 2600, 384, 160),
    (332, -96, 9232, 1945, 348, 151),
    (347, -130, 25861, 1731, 310, 155),
    (360, -214, 59159, 1760, 294, 153),
    (400, -270, 78416, 3427, 426, 59),
]


def joint(inputs=prices, directory=home):
    for X, a, s, w, p, j in inputs:
        tab = None if X == 325 else json.loads((directory / f"cert{X}.json").read_text())
        (f, g, h), (u, v, t) = reconstruct(tab)
        z, rem = divmod(-g, -x * (x + 1) ** 2 * (x + 2) ** 2 * (x + 3) ** 2)
        assert not rem and Q(4899, 1000) ** 2 > 24
        sturm(z, -Q(4899, 1000), 0)
        z, rem = divmod(-h, (1 - x) * (x + 6) * prod((x + i) ** 2 for i in range(5)))
        assert not rem
        sturm(z, -6, 1)
        v1 = 4320 * u + 61440 * v
        v2 = 4320 * v + 61440 * t
        assert 2 * v2 - h(6) == 1
        assert 2 * v1 - f(4) - f(-4) < Q(a, 100)
        assert 4320 * (f(4) + f(-4) - v1) + 61440 * (h(6) - v2) < Q(s, 100)
        assert -f(-4) < Q(w, 1000)
        poly = -f(-x) - Q(p, 360000) * W
        sturm(poly + Q(j, 10000), 1, 2)
        z, rem = divmod(poly, x - 2)
        assert not rem
        sturm(z, 2, Q(X, 100))
        print("Two-shell comparisons through", Q(X, 100))


def height():
    n = 3950
    assert b[0] == 1 and min(b) > 0
    j = x * (x + 2) * (x + Q(815, 1000)) ** 2 * (1 - Q(36, 100) * x) * (1 - Q(56, 100) * x)
    sturm(3 - j, 0, 2)
    a = expansion(j, 2)
    lo = n * a[0] - 66 * 3
    assert lo > 0 and lo * lo > n * 490 * sum(a[i] ** 2 / b[i] for i in range(1, 7))
    print("Short projection for r<1/4 passed")
    for X, rho, A, B, V, h in intervals:
        hi = 8 - Q(X, 50)
        assert Q(A, 100) ** 2 >= 4 * hi and 4 * hi < 9
        f = x * (x - 1) * (x - 2) * (x + Q(A, 100)) * (x + Q(B, 100)) ** 2
        sturm(Q(V, 1000) - f, 0, 1)
        a = [P([0]) for _ in range(7)]
        for j, w in enumerate(f):
            for i, t in enumerate(expansion(w * x**j, 2)):
                a[i] += t * x**j

        def even(v):
            assert not any(list(v)[1::2])
            return P(list(v)[::2])

        for count, target in [(64, h)] + ([(28, 11)] if X == 318 else []):
            lo = n * even(a[0]) - 2 * f(x / 2) - Q(count * V, 1000)
            assert 0 < hi < 2
            sturm(lo, Q(1, 4), hi)
            sturm(
                lo**2 - n * Q(target, 10) * even(sum(a[i] ** 2 / b[i] for i in range(1, 7))),
                Q(1, 4),
                hi,
            )
            print("Threshold", Q(X, 100), "for", count, "exceptions needs", Q(target, 10))
    assert 490 > 370 + 32 * Q(334, 100)


def mass():
    assert Q(2828, 1000) ** 2 < 8 < Q(283, 100) ** 2
    new = Q(3, 172) * (x + 3) * (x + 40) * odd
    p = expansion(new, 4)
    assert p[0] == 1 and min(p) > 0 and p[::2] == b[::2]
    sturm(Q(34, 10) - new, -2, -1)
    sturm(Q(334, 100) - R, -2, -1)
    sturm(Q(17, 1000) + W / 360, -2, -1)
    inc = 32 * Q(334, 27000)
    assert 8 + inc <= Q(8396, 1000)
    for X, rho, *_ in intervals:
        t = Q(X, 100)
        assert Q(566, 100) + 16 * odd(t) / (720 * (t + Q(2828, 1000))) + inc <= Q(rho, 1000) < 8
    Z = basis(16, 5)
    for X, c, u, v, w in [
        (320, 163000, 0, 3260000, 0),
        (318, 19830, 37430, 1358630, 4544690),
        (318, 7290, 68260, 1009290, 5258010),
    ]:
        f = c - u * Z[1] - v * Z[3] - w * Z[5] - 1000000 * W / 360
        sturm(f, -Q(X, 100), -1)
        assert min(f(i) for i in [0, 1, 2]) >= 0
    print("Defect charges and unpaired-set majorants passed")


def variance():
    bounds = [2160, 1524, 1080, 765, 540, 378, 262, 179, 120, 63, 36, 21, 12, 6, 3, 1, 0]
    for n, r in [(4240, 6), (3920, 12), (3520, 30), (3120, 75), (2720, 142)]:
        for h, a in enumerate(bounds):
            assert (a - r) * n**2 <= 2160 * max(0, n - 330 * h) ** 2, (n, h)
    t = 32 * x * x
    v = 100000 - 4725 * t + 71 * t * t
    assert 4725**2 < 4 * 71 * 100000
    g = expansion(t * (t - 1) * (t - 4) * (t - 9) * v)
    assert g[0] > 0 and 20160 * (100000 - 4725 * 16 + 71 * 256) < 165 * g[0]
    z = basis(1, 12)
    col = json.loads((home.parent / "paired/count.json").read_text())
    J = sum(10000 * g[j] ** 2 * z[j] / col[j] / g[0] ** 2 for j in range(2, 13, 2))
    nodes = [Q(i, 4) for i in range(3)]
    A = Matrix([[1, z[4](u), z[6](u)] for u in nodes])
    v = A.solve(Matrix([[J(u)] for u in nodes]))
    a, b, c = [v[i, 0] for i in range(3)]
    assert b < 0 and c < 0 and all(J(u) == a + b * z[4](u) + c * z[6](u) for u in nodes)
    assert a < -Q(566, 1000) and 2 * (J(1) - a - b - c) < 2501
    print("Dimension and variance comparisons passed")


def terminal():
    p = expansion(odd * (x + 3), 4, 15)
    assert min(p) >= 0 and 5760 + 32 * Q(51, 10) < 3140 * p[0]
    sturm(Q(51, 10) - odd * (x + 3), -2, -1)
    col = json.loads((home.parent / "segments/caps.json").read_text())[1]
    ks = [-1513, -10352, -323, 16337, 2593, -11228, -249]
    cost = Q(0)
    f = P([0])
    for j, y in enumerate(ks, 1):
        u = basis(1, j, 15)[j]
        cost += Q(y * y * (15 if j % 2 else 1), 100 * col[j])
        f += Q(y, 1000) * sum(Q(1, 15 ** (i // 2)) * t * x**i for i, t in enumerate(u))
    sturm(f - Q(999, 1000), -2, 0)
    assert Q(sum(col), 10000) < 1930 * (1 + Q(999, 1000) ** 2 / cost)
    assert Q(31, 100000 * 2160) * lam * 3140 * (1930 + 30 + 32) < Q(90, 100)
    print("Hemisphere and perpendicular counts passed")
    count = sum(check(tile(i, 4, 4), 24000 * 10**6) for i in range(32))
    print("Previous squared length four passed on", count, "additional tiles")
    p = Q(24000 * 2 * 32 + 4200 * 2 * 4320 + 5000 * 2 * 132000 + 290 * 3 * 1210000, 10**6)
    p += 2160 * Q(215 + 500 + 11 + 410 + 380, 1000)
    p += 5 * Q(55, 100) * Q(66, 10) * 41
    assert lam * p < 4320 * Q(149, 100)
    assert 2200 + Q(55, 100) * 41 < 4320 * Q(52, 100)
    print("Two costs below 2.40 combined")


def mark(d):
    n = 4320 - d
    v = Q(n, 2)
    if d <= 1600:
        q = 6 if d <= 80 else 12 if d <= 400 else 30 if d <= 800 else 75 if d <= 1200 else 142
        v = q + 2160 * (Q(2501, n) - Q(566, 1000))
    return v * Q(31 * 1210000, 2160 * 100000)


def totals():
    scale = 10**6 * 4320
    alpha = int((Q(368, 9) + Q(71, 100)) * scale)
    assert 9 * alpha == (368 + 9 * Q(71, 100)) * scale
    J = [int((mark(d) * scale).ceil()) for d in range(4321)]
    count = 0
    best = Q(100)
    uses = set()
    for delta in range(1, 4321):
        n = 4320 - delta
        h = 0
        for X, rho, _, _, _, next_h in intervals if delta < 370 else [(400, 8396, 0, 0, 0, 0)]:
            tables = [p for p in prices if p[0] >= X]
            for u in range(delta % 2, n + 1, 2):
                if 100 * (10 * delta - h) * n < 270 * (8000 - rho) * u:
                    break
                if X == 320 and u <= 30 and 100 * (10 * delta - 11) * n < 270 * (8000 - rho) * u:
                    continue
                d = delta + u
                # e_lower and e_upper are bounds for E times 10^6*d.
                lo = 8000000 * u * (u - delta)
                hi = rho * 1000
                if X <= 320:
                    hi = min(hi, 163000 * (u + 19))
                if X == 318:
                    hi = min(
                        hi,
                        19830 * (u - 1) + 37430 + 1358630 + 4544690,
                        7290 * (u - 1) + 68260 + 1009290 + 5258010,
                    )
                hi *= u * d
                if lo > hi:
                    continue
                assert delta > 1 or u == 1
                m = min(32, max(0, u - 1))
                if delta == 1:
                    shell = 13200000 * d
                else:
                    # Include 0.375 E here and round upwards.
                    shell = 10**30
                    for Y, q, s, w, p, z in tables:
                        value = (
                            10000 * (s + q * delta)
                            + 6000 * delta**2
                            + 1000 * w * u
                            + 100 * z * m * u
                        ) * d
                        value += ((375 - p) * (hi if p < 375 else lo) + 999) // 1000
                        if value < shell:
                            shell = value
                            used = Y
                    uses.add((X, used))
                base = (530000 * delta + 2400000 * u) * d + shell
                due = (
                    4320 * base
                    + (6620000 * n * delta + 2108000 * u * m - 6000000 * 2160 * u + J[d]) * d
                )
                gap = alpha * delta * d - due
                assert gap * 2 >= scale * delta * d, (delta, u, X, float(gap / (scale * delta * d)))
                count += 1
                if gap * best.denominator < best.numerator * scale * delta * d:
                    best = Q(gap, scale * delta * d)
                    where = delta, u, X
            h = next_h
    print(count, "cases passed, minimum margin", best, "at", where)
    print("Pairs of angle rows with cost tables used", sorted(uses))


if __name__ == "__main__":
    mass()
    joint()
    height()
    variance()
    terminal()
    totals()
