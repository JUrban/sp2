"""Two binary selections and character bounds. Exact in units of mass * sqrt(n).

Target here is 127/8 outside n=1, r in 1..6 (with r=0 dealt with separately).
All non-integer arithmetic is rational. No square-root rounding is needed.
"""

from fractions import Fraction as Q
from functools import cache
from math import isqrt
from collections import Counter

goal = Q(127, 8)
prices = tuple(Q(2**j, 2) for j in range(6))
counts = Counter()


def beats(n, z):
    return z**2 >= n * goal**2


@cache
def root(d):
    # Occupied fraction denominator for even accepted lattices.
    j = 1 + isqrt(255 // d)
    if d == 8:
        j = 8
    elif d in (12, 17) or 29 <= d <= 40 or 65 <= d <= 87:
        j += 1
    return j


@cache
def characters(r, g):
    # 2a+b >= 2r-g, maximizing (5/8)^a (3/4)^b.
    h = max(0, 2 * r - g)
    return Q(5, 8) ** (h // 2) * Q(3, 4) ** (h % 2)


@cache
def B(n, r, g, t):
    if t < 0:
        return Q(0)
    return Q(256, 2**g) * min(Q(3, 4) ** t, Q(1, root(n * 4**g)), characters(r, g))


def inner(n, r, g, t):
    U = [B(n, r, g + i, t - i) for i in range(t + 2)]
    best = U[0]
    if t == g == 0:
        return best

    def step(j, last, total, A, D):
        nonlocal best
        counts["inner prefixes"] += 1
        for k in range(last, len(prices)):
            x = prices[k]
            sumcost = total + x
            C = min(A, max(2 * x, U[j] + sumcost)) if x < 16 else A
            E = D + Q(3 + (g > 0) if j == 1 else 2, 8) / x
            best = max(best, C + E)
            # Later prices are at least x and the cap on A cannot increase.
            if j <= t and C + E + Q(t + 1 - j, 4) / x > best:
                step(j + 1, k, sumcost, C, E)

    step(1, 0, 0, best, Q(0))
    return best


def test():
    assert not beats(292, 256 + 5 + 10)
    # g>=6 gives A<=4, so the two rejection bounds always suffice.
    assert not beats(2, 4 + 5 + 10) and not beats(1, 4 + 5 + 5)
    for n in range(1, 292):
        if not n % 4:
            continue
        l = 2 if n % 2 == 0 else 1
        for r in range(1, 9):
            if n == 1 and r <= 6:
                continue
            counts["n,r"] += 1
            R = l * (1 + Q(r, 2))
            for g in range(6):
                if n * 4**g % 4 > 1:
                    continue
                for t in range(9):
                    counts["parameters"] += 1
                    A = B(n, r, g, t)
                    if not beats(n, A + 1 + Q(t, 2) + R):
                        continue
                    counts["inner"] += 1
                    F = inner(n, r, g, t)
                    if not beats(n, F + R):
                        continue
                    # At most r+1 outer groups. If r+1, the common
                    # zero set is empty. The largest price is either
                    # at least 2, or all prices are at most 1.
                    C = max(F + l * (Q(r, 2) + Q(5, 8)), l * (r + 1) + R)
                    print("outer", n, r, g, t, "F", F, "bound", min(F + R, C))
                    assert not beats(n, min(F + R, C))
                    counts["outer"] += 1
    # r=0. One bit, all cross pairs fractional.
    T = Q(1599, 100)
    assert T - Q(4, 3) / T > Q(159, 10)
    assert T - 4 / T > Q(1485, 100) and (Q(1485, 100)) ** 2 * 2 > 21**2
    assert T - 1 / (T - 2 / T) > Q(159, 10)
    print(sorted(counts.items()))


if __name__ == "__main__":
    test()
