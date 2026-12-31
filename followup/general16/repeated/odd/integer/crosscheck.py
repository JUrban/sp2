"""Independent checks for the integer-distance draft. No table input."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import lcm


def determinants():
    # Keep every determinant through 1026 and use the ACTUAL normalized
    # scale, without collapsing powers of four or grouping by m.
    # Work in units of 1/unit per occupied fraction.
    unit = (1 << 24) * lcm(*range(1, 17))
    assert 32**2 * 1024**2 < 1027 * 1023**2
    # Alternative price intervals, with the last extending indefinitely.
    # Endpoints shown in quarters.
    prices = [2, 3, 4, 5, 6, 7, 8, 10, 12, 16, 24, 32, 48, 64]
    pairs = list(combinations_with_replacement(range(len(prices)), 2))
    njobs, checks = 0, 0
    worst = Q(0)
    for r in range(9):
        # For larger Delta use the crude bound F <= (3/2)^r and
        # D <= (r+2)/2, reducing a to one if necessary.
        assert Q(3, 2) ** r + Q(r + 2, 2) <= 2 * 2**r
        for s in (0, 1):
            if r == 8 and s:
                continue
            for d in range(1, 1027 // (4**s) + 1):
                if not s and d % 4 in (2, 3):
                    continue
                delta = d * 4**s
                n = delta
                exponent = 0
                while n % 4 == 0:
                    n //= 4
                    exponent += 1
                if n == 1:
                    continue
                njobs += 1
                a = unit >> max(0, 8 - r - exponent)

                def ok(x, r=r, delta=delta):
                    return (16 * 1024 * x) ** 2 < (unit * 1023 * 2**r) ** 2 * delta

                # Maximize over all possible dimensions of the surviving
                # affine span. Use the actual 2^h and the covolume C.
                eligible = [0] * 3
                for h in range(r + 1):
                    m = 1
                    while m * m * delta * 4**r < 256 * 4**h:
                        m += 1
                    assert unit % m == 0
                    amount = min(unit * 3**h // 2**h, unit * 2**h // m)
                    for j in range(3):
                        if h + j <= r:
                            eligible[j] = max(eligible[j], amount)

                # If coarse bound works, no case division needed.
                if ok(eligible[0] + a * (r + 2) // 2):
                    continue
                for i, j in pairs:
                    checks += 1
                    x, y = prices[i], prices[j]
                    # Round mass UP when a denominator does not divide unit.
                    D = ((3 + s) * a + 2 * x - 1) // (2 * x) + (r * a + y - 1) // y
                    F = eligible[0]
                    if i + 1 < len(prices):
                        hi = prices[i + 1] * a // 4
                        F = min(F, max(eligible[1] + hi, 2 * hi))
                    if j + 1 < len(prices):
                        hi2 = prices[j + 1] * a // 4
                        F = min(F, max(eligible[2] + hi + hi2, 2 * hi2))
                    assert ok(F + D), (r, d, s, x, y)
                    worst = max(worst, Q((16 * (F + D)) ** 2, (unit * 2**r) ** 2 * delta))
    print("Non-grid cases", njobs, "alternative interval pairs tested", checks)
    print("Largest squared ratio on those pairs", worst)


def margins():
    eps = Q(1, 64)
    D = Q(11, 4)
    F = 16 - eps - D
    assert F / 4 > D + 3 * eps
    assert 1 / (2 * (F - 8)) < Q(1, 10)
    assert 16 - eps - Q(21, 10) > Q(138, 10)
    assert Q(3, 8) * (10 * Q(138, 10) - 128) > Q(21, 10) + 3 * eps
    assert Q(1549, 256) + 8 + Q(4, 3) + Q(1, 10) < 16 - eps
    assert 10 * eps + 10 < Q(32, 3)
    for b, D, k in ((4, 2, 2), (5, Q(3, 2), 3), (6, Q(3, 4), 5), (7, Q(1, 2), 9)):
        w = 16 - (23 * D + 55 * eps) / 7
        slack = w - Q(2**b, k)
        assert slack > 0
        print("Universal mass slack for b =", b, slack)
    assert 16 - eps - 1 - 1 > Q(64, 5)


def pair():
    for k in (2, 4):
        Y = [int(i < 4) + k * int(i == 0) for i in range(16)]
        Z = [int(i % 4 == 0) for i in range(16)]
        for t in (Y, Z):
            assert sum(x * x for x in t) % 4 == 0
            assert sum(t) % 2 == 0
            assert all(sum(x * ((i >> j) & 1) for i, x in enumerate(t)) % 2 == 0 for j in range(4))
        dist = Q(sum((x - y) ** 2 for x, y in zip(Y, Z)), 2)
        assert dist in (5, 11)
        print("Finite change at squared distance", dist)


if __name__ == "__main__":
    determinants()
    margins()
    pair()
