"""Independent final verification using a quadratic root and exact fractions."""

from fractions import Fraction as R
from functools import cache
from pathlib import Path
from math import isqrt, ceil, floor, lcm
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from heights_cross import limits, prices

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "weighted"))
from weights_cross import A, D, at, plus, scale, sign
from energy_cross import J

mu = R(5, 72)
ratio = R(".054")
a = R(".2915")
M = R(146)
g = scale(R(1, 720), D.odd)
coef = R(".0002135")
costs = D.costs + A.new


@cache
def rows(X):
    return [r for r in costs if r[0] >= X]


def charge(X):
    h = at(g, X) / (X + R("2.828"))
    L = 270 * (R("2.34") - 16 * h)
    q = scale(540, plus([-8 * h, 0, h], scale(R("2.83"), g), scale(-1, [0] + g)))
    k = floor(at(q, R("2.945")))
    assert k >= 0
    sign(plus(q, [-k]), R("2.945"), R(3), True)
    return L, k


def score(t, u, w, v, active):
    n = 4320 - t
    d = u + t
    low = R(8 * u * (u - t), d)
    high = (8 - v / 270) * u
    assert low <= high
    q = min(
        s + t * r + u * (b + z * w) + (R(".375") - p) * (high if p < R(".375") else low)
        for _, r, s, b, p, z in active
    )
    per = (R(".35") * n + 198 + R(".8") * w) * u + R(".02") * d * (n - u)
    q += R(".006") * t * t + R(".53") * t + R(".087") * (n - u) + R("1.189") * u + coef * per
    q += R(1, 4320) * (6 * (n * t - 2160 * u) + R(".62") * (n * t + R("3.4") * w * u))
    assert q < (R(368, 9) + R(".21")) * t
    return q / t


def bound(t, h, v, l, beta):
    # Each term in the upper bound on the right after dividing by U
    # decreases with U on its nonnegative interval. Clear denominators
    # and enclose the first root directly.
    n = 4320 - t
    w = l + 1
    lower = 1 + ceil((l - 41) / R(".011"))
    if n < lower:
        return 0
    if v >= 0 and n * (t - h) < lower * v:
        return 0
    if v < 0 and t - h < v:
        return 0
    upper = n
    if v > 0:
        upper = min(n, floor((t - h) * n / v), floor(t * (4320 / v - 1)))
    if upper < lower:
        return 0
    y = max(R(0), (mu * n - R("226.5")) * l - beta)
    p = M * (R("226.5") * w + beta)
    r = mu * l * l
    upper = min(upper, floor(p / r))
    if upper < lower:
        return 0
    # p-rU is nonnegative, n*t-vU is nonnegative.
    A = v * r
    B = -v * p - n * t * r - y * y / ratio
    C = n * t * p
    unit = lcm(A.denominator, B.denominator, C.denominator)
    A, B, C = [int(u * unit) for u in (A, B, C)]

    def test(u):
        return (A * u + B) * u + C >= 0

    if not test(lower):
        return 0
    if not test(upper):
        old = upper
        root = B * B - 4 * A * C
        assert root > 0
        upper = (2 * C) // (isqrt(root) - B)
        assert lower <= upper < old and test(upper) and not test(upper + 1)
    if n * (t - h) < upper * v:
        return 0
    return upper


def verify():
    assert 41 + 4319 * R(".011") < 89 and R("3.34") * 89 < 305 and R("3.34") * 89 + 299 < 650
    assert R("3.34") * R(".011") < 1
    assert prices[limits.index(354)] == 305 and prices[limits.index(364)] == 650
    assert max(x - R(".087") * (4320 - i) for i, x in enumerate(J[1:], 1)) <= 0
    for _, q, s, w, p, z in costs:
        assert (
            w
            + R("1.189")
            - R(".087")
            - 3
            - 8 * max(0, p - R(".375"))
            + coef * (R(".35") * 4020 + 198 - R(".02") * 8640)
            > 0
            and z > 0
        )
    total = 0
    worst = 0
    for raw, prev in zip(limits, [R(0)] + prices):
        if raw > 364:
            break
        X = R(raw, 100)
        L, k = charge(X)
        if raw == 354:
            assert L > R("3.34") * 89
        count = 0
        for w in range(46, 90):
            for j in range(1, 12):
                v = L - R("3.34") * w + k * (j - 1)
                beta = a * (1511 + 204 * j)
                for t in range(1, 300):
                    u = bound(t, prev, v, w - 1, beta)
                    if u:
                        count += 1
                        assert t > 1
                        z = score(t, u, w, v, rows(X))
                        if z > worst:
                            worst = z
                            loc = (X, w, j, t, u)
        total += count
        print("Through", X, "checked", count, "endpoints", flush=True)
    print(total, "maximum", worst, "at", loc)


if __name__ == "__main__":
    verify()
