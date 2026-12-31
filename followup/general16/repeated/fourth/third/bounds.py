"""Small parameter comparison for the three selections. Standard library only."""

from fractions import Fraction as Q
from functools import cache
from itertools import product, combinations_with_replacement

goal = Q(1599, 100)
cap = Q(312, 25)
half = Q(1, 2)
quarter = Q(1, 4)
eighth = Q(1, 8)
delta = Q(1, 32)
a = Q(3, 4)
b = Q(2, 3)
d = Q(5, 8)
grid = tuple(half * 2**j for j in range(6))
r = range(9)


@cache
def ambient(n, m, h, l):
    low = min(n, m)
    return 256 * a ** (m + h) * (Q(5, 6) ** max(0, m - h)) * a**l * b ** (low - l) * d ** (n - low)


def ranks():
    """Verify both monotone substitutions in the endpoint count separately."""
    lc = tc = 0
    for m, h in product(r, repeat=2):
        for g in r:
            for c in range(min(g, h) + 1):
                if h + g - c < m:
                    continue
                for j in range(h + 1):
                    # j inner restrictions remove j inner dimensions and u shared ones.
                    for u in range(max(0, j - h + c), min(c, j) + 1):
                        assert Q(5, 6) ** (g - u) * Q(16, 15) ** (c - u) <= Q(5, 6) ** max(0, m - h)
                        lc += 1
    for n, m in product(r, repeat=2):
        for p in range(m, 9):
            for s in range(n + 1):
                for e in range(s + 1):
                    if p + e < n:
                        continue
                    l = max(0, m - p + n - s)
                    assert 0 <= l <= min(m, n)
                    assert a ** (p - m + n - s) * b ** (s - e) * d**e <= a**l * b ** (
                        min(m, n) - l
                    ) * d ** max(0, n - m)
                    tc += 1
    print("rank checks", lc, tc)


def small(n, m):
    return max(n, m) <= 6 and n + m <= 8 and (max(n, m) < 6 or n + m <= 7)


def coarse():
    bad = []
    for n, m, h in product(r, repeat=3):
        if small(n, m):
            continue
        # l=min(n,m) maximizes ambient before the group improvement
        u = ambient(n, m, h, min(n, m))
        total = min(u, cap) + half * (n + m + h) + 3 * a
        assert total < goal, (n, m, h, total)
        bad.append((total, n, m, h))
    print("coarse checks", len(bad), "largest", *max(bad))


def prices():
    # Middle and top mass excess above one half per group, allowing
    # a quarter discount on a prescribed number of groups.
    top = []
    middle = []
    for n, m in product(r, repeat=2):
        if not small(n, m):
            continue
        Y = goal - n * half - a
        X = goal - n * half - delta - m * half - a
        assert X > n
        for j in range(n + 1):
            for off in range(1 + int(j < n)):
                T = (
                    half * j
                    + quarter * (n - j)
                    - off * eighth
                    + quarter * 2 ** (n - j) / (Y - half * j)
                )
                excess = T - half * n + off * quarter
                assert excess <= delta
                top.append((excess, n, j, off))
        for i in range(m + 1):
            for t in range(min(n, m) + 1):
                E = (
                    half * i
                    + quarter * (m - i)
                    - eighth * min(t, m - i)
                    - quarter * max(0, t - m + i)
                )
                E += quarter * 2 ** (m - i) / (X - half * i)
                excess = E - half * m + quarter * t
                assert excess <= delta
                middle.append((excess, n, m, i, t))
    print("top comparisons", len(top), "excess at most", *max(top))
    print("middle comparisons", len(middle), "excess at most", *max(middle))


# Integer units. The denominators of ambient and the avoidance estimates
# involve only powers of 2 and 3. The cap adds a factor 25.
scale = 2**64 * 3**20 * 25


def units(x):
    y = x * scale
    assert y.denominator == 1
    return int(y)


@cache
def lists(h):
    if not h:
        return [((0,), 0)]
    rows = []
    for xs in combinations_with_replacement(grid, h + 1):
        sums = [0]
        for x in xs:
            sums.append(sums[-1] + units(x))
        cost = sum(quarter / x for x in xs)
        if h > 1:
            cost += eighth / xs[0]
        rows.append((tuple(sums), units(cost)))
    return rows


@cache
def inner(h, w):
    # For each price list take the least upper bound over all prefixes.
    bounds = [units(w * b**j) for j in range(h + 1)]
    if h:
        bounds.append(0)
    ans = -1
    for pref, charge in lists(h):
        assert len(pref) == len(bounds)
        val = min(units(cap), min(x + y for x, y in zip(pref, bounds))) + charge
        ans = max(ans, val)
    return Q(ans, scale)


def final():
    out = []
    tests = 0
    for n, m, h in product(r, repeat=3):
        if not small(n, m):
            continue
        for l in range(1 + min(n, m)):
            w = ambient(n, m, h, l)
            total = inner(h, w) + half * (n + m) - quarter * l + 2 * delta
            assert total < goal, (total, n, m, h, l)
            out.append((total, n, m, h, l))
            tests += len(lists(h))
    print("four-parameter tuples", len(out), "price lists before caching", tests)
    for n in range(7):
        val, _, m, h, l = max(row for row in out if row[1] == n)
        print("n", n, "bound", val, "at m h l", m, h, l)
    print("all below", goal)


if __name__ == "__main__":
    ranks()
    coarse()
    prices()
    final()
