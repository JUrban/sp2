"""Second check of the two scalar exclusions, using piecewise quadratic extrema."""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement as multisets

if not __debug__:
    raise RuntimeError("Enable assertions")

# All intervals here are in thousandths.
bands = [
    (998, 1002),
    (1588, 1612),
    (1998, 2003),
    (2123, 2127),
    (2398, 2402),
    (2498, 2502),
    (2808, 2842),
    (3098, 3122),
    (3678, 4002),
]
cover = [(2460, 2480), (2600, 2620), (2660, 2680), (2790, 2820), (3110, 3120)]


def line(p, x):
    return p[0] * x + p[1]


def limits(terms, L, R):
    a = 1 + sum(s * s for s, t in terms)
    b = -2000 + sum(s * t for s, t in terms)
    c = 2000**2 + sum(t * t for s, t in terms)

    def value(x):
        return a * x * x + 2 * b * x + c

    vertex = min(R, max(L, Q(-b, a)))
    return value(vertex), max(value(L), value(R))


def check(domain, bands, target, radius):
    types = []
    knots = set()
    for (a, b), (c, d) in multisets(bands, 2):
        lows = ((0, 0), (1, -b), (-1, c))
        highs = ((1, -a), (-1, d))
        types.append((lows, highs))
        for (s, t), (u, v) in combinations(lows + highs, 2):
            if s != u:
                knots.add(Q(v - t, s - u))
    count = 0
    for start, end in domain:
        points = sorted({Q(start), Q(end)} | {x for x in knots if start < x < end})
        for L, R in [*zip(points, points[1:]), *zip(points, points)]:
            x = (L + R) / 2
            choices = []
            for lows, highs in types:
                p = max(lows, key=lambda e: line(e, x))
                q = min(highs, key=lambda e: line(e, x))
                if line(p, x) > line(q, x):
                    continue
                for y in [L, R]:
                    assert max(line(i, y) for i in lows) == line(p, y)
                    assert min(line(i, y) for i in highs) == line(q, y)
                    assert 0 <= line(p, y) <= line(q, y)
                choices.append((p, q))
            for rec in multisets(choices, 15):
                lo, hi = zip(*rec)
                a = limits(lo, L, R)[0]
                b = limits(hi, L, R)[1]
                assert a > target + radius or b < target - radius, (L, R, a, b)
                count += 1
    print("Excluded", count, "multisets on linear pieces and endpoints")


missed = list(zip([0] + [v for u, v in cover], [u for u, v in cover] + [3420]))
check(missed, bands, 2000000, 6000)
print("A / 0.001 is in", cover)
check([(0, 3100)], [(u - 1, v + 1) for u, v in cover], 1000000, 3000)
print("No second family")
