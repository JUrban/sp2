"""Exact contact estimates for the wide interval, using FLINT and integer accounting."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "segments"))
from local import Q, basis, reconstruct, x, sturm
from verify import expansion, P

odd = x * (x * x - 1) * (x * x - 4)
R = Q(3, 4) * (x + Q(283, 100)) * odd
b = expansion(R, 4)

# X in hundredths, rho in thousandths, p in thousandths,
# the two free height coefficients in hundredths, lower moment bound times ten
intervals = [
    (315, 6280, 410, 261, 101, 6),
    (320, 6341, 396, 253, 99, 26),
    (340, 6630, 350, 220, 88, 460),
    (355, 6900, 320, 190, 77, 1750),
    (370, 7210, 300, 155, 63, 4000),
]


def height():
    n = 3920
    assert b[0] == 1 and min(b) > 0
    j = x * (x + 2) * (x + 1) ** 2
    a = expansion(j, 2)
    lo = n * a[0] - 2 * j(Q(1, 4))
    assert lo > 0 and lo * lo > n * 400 * sum(a[i] ** 2 / b[i] for i in range(1, len(a)))
    print("Short projection for r<1/4 passed")
    for X, _, _, A, B, h in intervals:
        hi = 8 - Q(X, 50)
        assert Q(A, 100) ** 2 > 4 * hi and 4 * hi < 9
        f = x * (x - 1) * (x - 2) * (x + Q(A, 100)) * (x + Q(B, 100)) ** 2
        a = [P([0]) for _ in range(7)]
        for j, w in enumerate(f):
            for i, t in enumerate(expansion(w * x**j, 2)):
                a[i] += t * x**j

        def even(v):
            assert not any(list(v)[1::2])
            return P(list(v)[::2])

        lo = n * even(a[0]) - 2 * f(x / 2)
        assert 0 < hi < 2
        sturm(lo, Q(1, 4), hi)
        sturm(lo**2 - n * Q(h, 10) * even(sum(a[i] ** 2 / b[i] for i in range(1, 7))), Q(1, 4), hi)
        print("Threshold", Q(X, 100), "requires moment per contact above", Q(h, 10))


def signs():
    assert Q(2828, 1000) ** 2 < 8 < Q(283, 100) ** 2
    assert min(expansion(odd, 4)) >= 0
    (f, _, _), _ = reconstruct()
    assert f(-4) > -Q(26, 10)
    Z = basis(16, 3)[3]
    assert Z(2) == Q(1, 20)
    p = Q(163, 1000) * (1 - 20 * Z) - x * odd / 360
    sturm(p, -Q(16, 5), -2)
    assert min(p(j) for j in range(-2, 3)) >= 0
    for X, rho, price, *_ in intervals + [(400, 8000, 300)]:
        t = Q(X, 100)
        if X < 400:
            assert Q(566, 100) + 16 * odd(t) / (720 * (t + Q(2828, 1000))) <= Q(rho, 1000)
        v, r = divmod(-f(-x) - Q(price, 360000) * x * odd, x - 2)
        assert not r
        sturm(v, 2, t)
    print("All joint-price and obtuse-mass comparisons passed")


def terminal():
    lam = 1 + Q(1, 10**13)
    p = Q(4200 * 2 * 4320 + 5000 * 2 * 132000 + 290 * 3 * 1210000, 10**6)
    p += 2160 * Q(215 + 500 + 11 + 410 + 380, 1000)
    p += 5 * Q(55, 100) * Q(66, 10) * 41
    assert lam * p < 4320 * Q(149, 100)
    assert 2200 + Q(55, 100) * 41 < 4320 * Q(52, 100)
    assert Q(31, 100000 * 2160) * lam * 3050 * (2300 + 408) < Q(119, 100)
    print("Three rounded costs passed")


def mark(d):
    n = 4320 - d
    value = Q(n, 2)
    if d <= 800:
        m = 6 if d <= 80 else 12 if d <= 400 else 36
        value = m + Q(139, 1000) * (Q(42717400, n) - 9199)
    return value * Q(31 * 1210000, 2160 * 10**5)


def totals():
    scale = 1000 * 4320
    alpha = int((Q(368, 9) + Q(71, 100)) * scale)
    assert 9 * alpha == (368 + 9 * Q(71, 100)) * scale
    J = [int((mark(d) * scale).ceil()) for d in range(4321)]
    count = 0
    best = Q(100)
    for delta in range(1, 4321):
        n = 4320 - delta
        h = 0
        for X, rho, p, _, _, next_h in intervals if delta < 400 else [(400, 8000, 300, 0, 0, 0)]:
            for u in range(delta % 2, n + 1, 2):
                if 100 * (10 * delta - h) * n < 270 * (8000 - rho) * u:
                    break
                d = delta + u
                if delta == 1 and u != 1:
                    continue
                # e is the lower bound on E times 1000*d. hi is an upper bound on E times 1000.
                e = 8000 * u * max(0, u - delta)
                hi = rho * u
                if X <= 320:
                    hi = min(hi, 163 * (u + 19) * u)
                if e > d * hi:
                    continue
                if delta == 1:
                    shell = 13200 * d
                    assert e == 0
                else:
                    shell = (33650 - 900 * delta + 6 * delta**2 + 2600 * u) * d
                # Units scale*d. Include (375-p) times E /1000 using the correct sign.
                base = (530 * delta + 2680 * u) * d + shell
                due = 4320 * base + (6620 * n * delta - 6000 * 2160 * u + J[d]) * d
                if p >= 375:
                    due += (4320 * (375 - p) * e + 999) // 1000
                else:
                    due += (4320 * (375 - p) * hi * d + 999) // 1000
                gap = alpha * delta * d - due
                assert gap * 2 >= scale * delta * d, (delta, u, X, float(gap / (scale * delta * d)))
                count += 1
                if gap * best.denominator < best.numerator * scale * delta * d:
                    best = Q(gap, scale * delta * d)
                    where = delta, u, X
            h = next_h
    print(count, "cases passed, minimum margin", best, "at", where)


if __name__ == "__main__":
    height()
    signs()
    terminal()
    totals()
