"""Rational check of the four full-rank obstructions, using Python 3.10+."""

from fractions import Fraction as Q
from math import ceil, comb
from functools import lru_cache

N = 4320
# Upper limits from the earlier class-section calculation, relaxed to
# 60 in affine dimension at least ten. They are checked in column.py.
M = (3424, 2372, 1716, 1211, 803, 496, 316, 203, 120, 73, 60, 60, 60, 60, 60, 60)


def rootlines(g):
    return 3 * g * (g + 2) // (10 - g)


def scalar_tests():
    assert N == 4320
    assert (rootlines(5), rootlines(7)) == (21, 63)
    # Opposite bound 126 covers the four rows below.
    assert 4020**2 > 3780 * (4020 + Q(126, 7) + Q(235200, 1024))
    assert 3840**2 > 3780 * (3840 + Q(126, 7))
    assert 5 * 60 <= 300 and 4 * 73 <= 300
    assert comb(24, 2) > 255 and comb(17, 2) > 127
    # Weighted F + (106/167) R eliminates the distance-seven adjacency.
    a = Q(106, 167)
    assert Q(1, 1024) - a * Q(167, 108544) == 0
    assert Q(1, 7) - a * Q(37, 53) < 0
    assert 15 * (1 + a - N * (Q(1, 3780) + a / 14310)) / (Q(17, 924) + Q(17, 3498) * a) == Q(
        3564, 17
    )
    assert Q(108544, 167) < 650 and Q(108544, 167 * 14310) > Q(9, 200)
    print("PASS scalar margins")


def components(g, t):
    # Return component options (rank, size, charge to unit dimension, cost).
    yield 1, 1, 0, Q(0)
    for m in range(3, g + 2):
        for k in range(m + 1, rootlines(m) + 1):
            start = max(k - 1, ceil(Q(2 * k * (k - m), m)))
            if m <= g:
                yield m, k, m, Q(5 * start, 3) + 4 * k * t
            costs = []
            for e in range(start, comb(k, 2) + 1):
                p = 2 * k + 2 * e
                if (m - 1) * p * p + (2 * k * k - p) ** 2 <= (4 * k + 2 * e) * k * k * (m - 1):
                    costs.append(Q(5 * e, 3) + t * (4 * (k - 1) - Q(4 * e, k)))
            if costs:
                yield m, k, m - 1, min(costs)


@lru_cache(None)
def classes(g, t):
    """Minimum ordered incidence plus t times projection energy per class."""
    if g == 16:
        assert t == 0
        C = {}
        for m in range(1, 17):
            for k in range(m, N + 1):
                e = ceil(Q(2 * k * (k - m), m))
                minus = min(e, (64 * (k + e) - k * k) // 128)
                C[m, k] = 2 * e - Q(minus, 3)
        return C
    opts = list(components(g, t))
    P = [{(0, 0): Q(0)}] + [{} for _ in range(16)]
    C = {}
    for m in range(1, 17):
        for h, k, r, c in opts:
            if h > m:
                continue
            for (s, b), v in P[m - h].items():
                if s + r > g:
                    continue
                q = (s + r, b + k)
                if q not in P[m] or c + v < P[m][q]:
                    P[m][q] = c + v
        for (_, k), v in P[m].items():
            if (m, k) not in C or v < C[m, k]:
                C[m, k] = v
    return C


def rows(w, R, g, t):
    # Isolates. The one occupied zero label would have size <= 2R.
    yield (0, 0), 4 * t, (Q(1, 2 * R * w), Q(1, 2 * R * w + 1300), Q(1), 0, 0, 0)
    for (m, k), v in classes(g, t).items():
        d = m - 1
        yield (
            (m, k),
            v / k,
            (
                Q(1, w * k + 2 * M[d]),
                Q(1, w * k + 1300),
                0,
                Q(d >= 8, k),
                Q(d >= 9, k),
                Q(d >= 10, k),
            ),
        )


def budgets(w, R):
    return (1, Q(100, 109), 2 * R, 127, 23 if w == 256 else 16, 15)


def projection(g):
    a = {5: Q(5, 3), 7: Q(11, 5), 16: Q(4)}[g]
    assert a >= Q(g, 4) and (a - Q(g, 4)) ** 2 >= Q(3564, 17 * N) * g * (1 - Q(g, 16))
    return N * a


def check(w, R, g, t, mult):
    assert (g, t) in [(16, 0), (5, 2), (7, 10)] and w in (128, 256) and 0 < R <= 63
    if g < 16:
        assert R == rootlines(g)
    assert min(mult) >= 0 and len(mult) == 6

    def dot(u, v):
        return sum(a * b for a, b in zip(u, v, strict=True))

    worst = None
    count = 0
    for name, p, U in rows(w, R, g, t):
        count += 1
        score = p + dot(U, mult)
        if worst is None or score < worst:
            worst, case = score, name
    lower = N * worst - dot(budgets(w, R), mult) - t * projection(g)
    print(
        "w R g t",
        w,
        R,
        g,
        t,
        "cases",
        count,
        "tightest",
        case,
        "site minimum",
        worst,
        "incidence lower bound",
        lower,
        "excess >",
        ceil(lower - 680 * R) - 1,
    )
    assert lower > 680 * R


if __name__ == "__main__":
    assert __debug__
    scalar_tests()
    check(256, 21, 5, 2, (33831, 31000, Q(933, 100), Q(167, 10), 19, 131))
    check(128, 63, 7, 10, (40747, 95429, Q(186, 10), 0, Q(574, 10), 380))
    check(256, 14, 16, 0, (19489, 11003, Q(64, 10), 8, Q(96, 10), 71))
    check(128, 45, 16, 0, (28542, 24072, Q(166, 10), 25, Q(315, 10), 229))
    print("PASS all four obstructions")
