"""Exact price and threshold comparisons for the binary plane.

A, R, w denote mass. Prices bigger than 16 use price 16 and the
corresponding avoidance inequality is then harmless.
"""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
from functools import cache
from collections import Counter

prices = [Q(2**j, 2) for j in range(6)]
cut = Q(31, 16)
Fmin = Q(619, 40)  # 15.475
Amin = Fmin - 2
loss = Q(33, 40)
thresholds = (0, Q(128, 10), Q(64, 6), 8, 8)
counts = Counter()


@cache
def free(t, j, universal):
    if j > t:
        return 0
    return 2 ** (8 - t) * (Q(3, 2) ** (t - j) - Q(1 if universal else 2, 4))


def inner():
    for t in range(9):
        for universal in [False, True]:
            for n in range(1, t + 2 - universal):
                for xs in combinations_with_replacement(prices, n):
                    counts["price lists"] += 1
                    R = sum(Q(1, 4) / x for x in xs) + (0 if universal else Q(1, 8) / xs[0])
                    A = Fmin - R
                    if any(A > sum(xs[:j]) + free(t, j, universal) for j in range(n + 1)):
                        continue
                    counts["survive avoidance"] += 1
                    assert R <= 2, (t, universal, xs, R)
                    if R > cut:
                        counts["upper edge"] += 1
                        assert universal and t == n == 4 and xs[-1] == Q(1, 2), (
                            t,
                            universal,
                            xs,
                            R,
                        )
                    if not universal:
                        continue
                    d = Q(1, 2)
                    A = 16 - R - d - Q(1, 40)
                    for h in range(max(t, 1), 9):
                        counts["character dimensions"] += 1
                        w = A - Q(16, 7) * (R + Q(3, 2) * d + Q(3, 40))
                        if t == n:
                            w = max(w, A - sum(xs))
                        if w > Q(3, 4) * 2 ** (8 - h):
                            counts["excluded by capacity"] += 1
                            continue
                        assert h <= 4 and w > thresholds[h], (h, t, xs, R, w)
                        counts[f"h={h}"] += 1


def transition():
    # Improve the preliminary upper bound
    # on e three times and bound b+d by convexity for fixed bd <= 1/4.
    upper = Q(1, 200) + Q(200, 3199)  # a >= 3199/800
    for _ in range(3):
        lo = Q(1, 10) - upper
        new = 16 - upper - max(lo + 1 / (4 * lo), 1)
        upper = Q(1, 200) + 1 / (4 * new)
        print("a >=", new, "e <=", upper)
    assert upper <= Q(1, 40)
    # First vacancy test, p <= 3/8, A >= 13.975-d, u<=1/(4d).
    for d in [Q(3, 40), Q(1, 2)]:
        A = Q(559, 40) - d
        u = 1 / (4 * d)
        assert A > Q(9, 4) * u
        assert Q(5, 8) * A - Q(5, 32) * u > 8
    # For p>=7/16 use the runs up to d=.22, the phase estimate thereafter.
    split = Q(11, 50)

    def value(d, phase):
        A = Q(559, 40) - d
        return Q(7, 32) * (A - 2 / d if phase else A / 3) - d - Q(31, 40)

    for d, phase in [(split, False), (split, True), (Q(1, 2), True)]:
        print("quarter margin", d, phase, value(d, phase))
        assert value(d, phase) > 0
    assert Amin > Q(40, 3)
    assert Q(3, 8) * (10 * (Fmin - cut) - 128) > cut + loss
    assert 10 * Amin - 128 > 2 and Amin - 8 > 2
    assert Q(1549, 256) + 8 + Q(4, 3) + 1 / (6 * (Amin - 8)) < Fmin
    assert Q(7, 16) * Amin > 2 + loss


def product():
    # Root counts in one E8 factor with h=2 or h=3, at occupancy
    # greater than 1/6 and 1/4 respectively.
    for h in [2, 3]:
        # A1..A4, D4,D5 for h=2. A1,A2 for h=3.
        n = 6 if h == 2 else 4
        comps = [(a, a * (a + 1)) for a in range(1, n - 1)]
        comps.extend((a, 2 * a * (a - 1)) for a in range(4, n))
        best = [0]
        for j in range(1, 9):
            best.append(max([best[-1]] + [best[j - i] + v for i, v in comps if i <= j]))
        print("root bounds", h, best)
        assert best[-1] == (52 if h == 2 else 24)
        if h == 3:
            assert 81 % 64 != 0
    assert all(
        sum(
            (u * x + v * y + w * z + a * x * y + b * y * z + c * z * x) % 2
            for x in range(2)
            for y in range(2)
            for z in range(2)
        )
        >= 2
        for mask in range(1, 64)
        for u, v, w, a, b, c in [[(mask >> j) & 1 for j in range(6)]]
    )


def last():
    Omax = Q(63, 40)
    w = Fmin - Omax
    assert w > 12 and w == Q(139, 10)
    for p in (Q(7, 32), Q(3, 7), Q(15, 32)):
        # When 7p/3 < 1 bound O+w_o by 1.575/p.
        B = (1 - p) * Fmin + min(0, Q(7, 3) * p - 1) * (Omax / p)
        print("signed slice", p, B)
        assert B > 8
    assert Q(5, 8) * w - Q(1, 16) * 8 > 8  # two D4 characters
    assert Q(25, 32) * (w - (16 - w)) > 8  # p<7/32, h=3
    assert 56 * 16 >= 3 * 256 and 24 * 16 >= 3 * 128


if __name__ == "__main__":
    transition()
    product()
    last()
    inner()
    print(sorted(counts.items()))
