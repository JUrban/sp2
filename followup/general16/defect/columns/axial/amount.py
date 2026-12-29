"""Exact final comparison including the small unpaired sets."""

import sys
from pathlib import Path
from fractions import Fraction as Q
from kernel import extra, eta, target
from kernel_cross import angular, unit, zonal

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[3] / "solo16/annulus/weighted"))
from weights_cross import D, A

ratio = Q(18, 25)
cost = Q(31 * 1210000, 100000 * 2160)
limit = Q("41.48")
N = [0, 1, 3, 6, 12, 21, 36, 63, 120, 179, 262, 378, 540, 765, 1080, 1524, 2160]


def fw(h):
    x = ratio * h
    k = x // 1
    y = x - k
    return (1 - y) * N[max(0, 16 - k)] + y * N[max(0, 15 - k)]


def marked():
    assert eta == ratio * Q(".0002135")
    assert fw(23) == 0
    values = [fw(h) for h in range(24)]
    best = 0
    for d in range(1, 4321):
        p = 4320 - d
        if p:
            b = max(v - 2160 * max(0, Q(p - 330 * h, p)) ** 2 for h, v in enumerate(values))
            assert b >= 0
            j = cost * min(Q(p, 2), b + 2160 * (Q(2501, p) - Q(".566")))
        else:
            j = 0
        c = j + Q(".02") * eta * p * d - Q(".125") * d
        best = max(c, best)
        assert c < 17, d
    print("All 4320 residuals below", best * 10**5 // 1 + 1, "hundred-thousandths")
    # Transfer to the earlier pointwise comparison at large d.
    assert limit > Q(368, 9) + Q(".21") + Q(".366")
    assert limit < Q(368, 9) + Q(".61")
    for d in range(50, 4321):
        p = 4320 - d
        # The old b(d) is at least six through 1600.
        b = Q(p, 2) if d > 1600 else 6 + 2160 * (Q(2501, p) - Q(".566"))
        assert 17 + Q(".125") * d <= cost * b + Q(".366") * d


def small():
    assert Q("13.2") + Q(".53") + 17 + 2 * Q(".125") + Q(".823") + eta * 4320 + Q("6.182") < limit
    top = cnt = 0
    # X, rho without the increment, H thresholds from the earlier table
    prev = 0
    for X, r, _, _, _, H in D.cuts:
        h = prev
        prev = H
        rho = r + Q(".099")
        for t in range(2, 50):
            for u in range(t % 2, 50 - t, 2):
                n = 4320 - t
                if (t - h) * n < 270 * (8 - rho) * u:
                    continue
                if X == Q("3.2") and u <= 30 and (t - Q("1.1")) * n < 270 * (8 - rho) * u:
                    continue
                cap = rho * u
                for z, c, a, b, g in D.small:
                    if X <= z:
                        cap = min(cap, u * (c * (u - 1) + a + b + g))
                lower = Q(8 * u * (u - t), t + u)
                if cap < lower:
                    continue
                count = u * min(40, max(u - 1, 0))
                charge = min(
                    q * t
                    + s
                    + Q(".006") * t * t
                    + w * u
                    + z * count
                    + (Q(".375") - p) * (lower if p > Q(".375") else cap)
                    for y, q, s, w, p, z in D.costs + A.new
                    if y >= X
                )
                value = (
                    charge
                    + Q(".53") * t
                    + 17
                    + Q(".125") * (t + u)
                    + Q(".823") * u
                    + eta * (1710 * u + Q(".8") * count)
                )
                value += (6 * (n * t - 2160 * u) + Q(".182") * (n * t + Q("3.4") * count)) / 4320
                assert value < limit * t, (t, u, X, value / t)
                top = max(top, value / t)
                cnt += 1
    assert prev > 50
    print(cnt, "small cases passed, maximum cost per deficit", top)


def main():
    assert Q("3.38") * 45 > 152
    w = [146, 7109, 0, 86541, 61007, 250675, 187435, 3631056]
    for k in [-4, -2, 0, 2, 3, 4, 5, 6, 7]:
        x = Q(k, 2)
        assert target(x) * unit == angular(-k)
        y = w[0] - sum(v * zonal(16, j, -x / 4) for j, v in enumerate(w[1:], 1))
        assert target(x) * 10000 < y
    assert (w[0] * 1067 + sum(w[1:])) < 4400000
    assert extra / 100 < -Q("1.404")
    for d in range(2, 420):
        n = 4320 - d
        m = d * (Q("1.931") + Q(".655") - limit + Q(".006") * d + Q("6.182") * n / 4320)
        assert m + Q(".007571") * n * d < 0
        if d >= 170:
            assert 142 + (Q("4.4") - Q("1.404")) * 1068 + m < 0
    print("Nine zonal signs and all deficit comparisons passed")


if __name__ == "__main__":
    assert __debug__
    marked()
    small()
    main()
