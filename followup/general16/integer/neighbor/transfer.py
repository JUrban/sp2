"""Integer comparison for local configurations on the two-block grid.
Run Python 3.10+ without -O. No optimization solver or input tables.
"""

from itertools import combinations_with_replacement
from collections import Counter


def components(k):
    path = tuple((i, -i - 1) for i in range(1, k))
    yield path
    yield path + ((-1, -2),)
    if k == 2:
        yield path + ((-1, 2),)
        yield path + ((-1, 2), (1, 2))
        yield path + ((-1, 2), (1, 2), (-1, -2))
    else:
        yield path + ((k, -1),)
        yield path + ((-1, -2), (k - 1, k))


def shapes():
    cases = sorted((k, u) for k in range(2, 9) for u in components(k))

    def add(t, m, n):
        yield t
        if n == 8:
            yield tuple(tuple(-j if abs(j) == 8 else j for j in c) for c in t)
        for i in range(m, len(cases)):
            k, u = cases[i]
            if k + n > 8:
                break
            v = tuple(tuple(j + (n if j > 0 else -n) for j in c) for c in u)
            yield from add(t + v, i, k + n)

    yield from add((), 0, 0)


def scores(t):
    # A one bit denotes the minus sign.
    def mark(w, i):
        return (w >> (abs(i) - 1)) % 2 == (i < 0)

    def score(w):
        s = 7
        for i, j in t:
            c = mark(w, i) + mark(w, j)
            if c == 2:
                return 0
            s += c
        return s

    odd = {w: score(w) for w in range(256) if w.bit_count() % 2}
    costs = sorted(
        sum(odd[w ^ (1 << i)] for i in range(8))
        for w in range(256)
        if w not in odd and score(w) > 0
    )
    return sum(odd.values()), costs


def bounds():
    # Key = (number of C, number of A, free signed axes).
    stats = Counter()
    caps = {}
    for t in shapes():
        d = len(t)
        a = 16 - len({i for c in t for i in c})
        stats[d] += 1
        total, costs = scores(t)
        for h in range(min(len(costs), 16 - d) + 1):
            bound = 2 * (total - sum(costs[:h]))
            if bound >= 0:
                k = d, h, a
                caps[k] = max(caps.get(k, 0), bound)
    print("shapes including empty", sum(stats.values()), [stats[i] for i in range(17)])
    print("profiles", len(caps))
    return caps


def limit(k):
    d, h, a = k
    return 2 * min(a, 8 // h) if h else 2 * a


def budget(k, x):
    d, h, a = k
    return 7 * (256 - 16 * d - 16 * h - 8 * x + h * x)


def check():
    caps = bounds()
    for k in caps:
        assert caps[k] <= budget(k, 0), k
        if caps[k] == budget(k, 0) and k[0]:
            assert sum(k[:2]) == 16 and k[2] <= 1

    def upper(k, j, x):
        d = k[0]
        per = 42 + 4 * d if d else 56
        u = min(caps[k], per * (2 * j[2] - x))
        if not d:
            u = min(u, budget(k, x))
        return u

    count = tight = 0
    for k, j in combinations_with_replacement(caps, 2):
        for x in range(1, min(limit(k), limit(j)) + 1):
            excess = upper(k, j, x) + upper(j, k, x) - budget(k, x) - budget(j, x)
            assert excess <= 0, (k, j, x, excess)
            count += 1
            if excess == 0:
                tight += 1
                if k[0] + j[0]:
                    assert sum(k[:2]) + sum(j[:2]) + x >= 32
    print("all zero-cross profiles pass")
    print("positive-cross comparisons", count, "tight", tight)


if __name__ == "__main__":
    check()
