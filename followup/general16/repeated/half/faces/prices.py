"""Exact avoidance bounds for two exterior tests, with one optional price at zero."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement
from math import comb

FMIN = Q("14.975")
SWITCH = Q("15.3125")
HIGH = Q(29, 16)
LOW = Q(25, 16)
PRICES = [Q(2**i, 2) for i in range(6)]


@cache
def avoidance(t, j, g, u):
    if j > t:
        return 0
    value = 0
    for i in range(t - j + 1):
        m = max(u, i)
        value += comb(t - j, i) * Q(1, 2**m) * Q(3, 4) ** (2 - min(m, g))
    return 2 ** (8 - t) * value


def test(g):
    counts = Counter()
    for t in range(9):
        for u in (0, 1):
            for n in range(1, t + u + 1):
                for xs in combinations_with_replacement(PRICES, n):
                    counts["lists"] += 1
                    ceiling = Q(u, 8) / xs[0] + sum(Q(1, 4) / x for x in xs)
                    accepted = min(avoidance(t, j, g, u) + sum(xs[:j]) for j in range(n + 1))
                    if accepted + ceiling < FMIN:
                        continue
                    counts["retained"] += 1
                    assert ceiling <= HIGH
                    if ceiling > LOW:
                        counts["upper"] += 1
                        assert g and u and accepted + ceiling <= SWITCH
    assert counts["lists"] == 17856
    print(
        "g",
        g,
        "lists",
        counts["lists"],
        "retained",
        counts["retained"],
        "above 25/16",
        counts["upper"],
    )


if __name__ == "__main__":
    for g in range(3):
        test(g)
