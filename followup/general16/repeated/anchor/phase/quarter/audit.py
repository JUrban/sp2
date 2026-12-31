"""Independent finite checks for the lattice reduction.
Use rank partitions and coset norms in twelfths. Generate cyclic or
binary discriminant tables and compute all binary subspace averages.
"""

from collections import Counter
from itertools import product
from math import isqrt, prod
from fractions import Fraction as F

# In the allowed range of occupancy only A1-A7, D4-D8 and E6 can occur.
# Each value gives (rank, roots, reciprocal occupancy cap, group shape,
#                   12 times the minimum squared lengths in its classes).
data = {}
for i in range(1, 8):
    data["A" + str(i)] = (
        i,
        i * (i + 1),
        i + 1,
        (i + 1,),
        [F(12 * j * (i + 1 - j), i + 1) for j in range(i + 1)],
    )
for i in range(4, 9):
    data["D" + str(i)] = (i, 2 * i * (i - 1), i, (4,) if i % 2 else (2, 2), [0, 3 * i, 12, 3 * i])
data["E6"] = (6, 72, 7, (3,), [0, 16, 16])


def bits(group, norms):
    coords = list(product(*(range(k) for k in group)))
    L = [i for i, v in enumerate(coords) if all(2 * x % k == 0 for x, k in zip(v, group))]
    assert len(L) in (1, 2, 4)
    w = [norms[i] for i in L]
    return len(w), max(w), max(F(sum(w), len(w)), F(max(w), 2))


stats = {x: bits(*args[3:]) for x, args in data.items()}


def partitions(u, v=8):
    if u == 0:
        yield ()
    for i in range(min(v, u), 0, -1):
        for p in partitions(u - i, i):
            yield (i,) + p


def systems():
    options = {}
    for name, row in data.items():
        options.setdefault(row[0], []).append(name)
    for u in range(1, 17):
        for p in partitions(u):
            for S in product(*(options[i] for i in p)):
                if any(v == w and a > b for v, w, a, b in zip(p, p[1:], S, S[1:])):
                    continue
                grades = [data[x] for x in S]
                R = sum(t[1] for t in grades)
                e = prod(prod(t[3]) for t in grades)
                Max = 400 // max(t[2] for t in grades) ** 2
                Min = max(5, (512**2 - 1) // (R + 32) ** 2 + 1)
                for D in range(Min, Max + 1):
                    if D % 16 not in (1, 4, 5, 8, 9, 12, 13):
                        continue
                    if u == 16 and (D * e != isqrt(D * e) ** 2 or e < D or e % D):
                        continue
                    n = prod(stats[x][0] for x in S)
                    ratio = (1 if D % 2 else 4) * 2 ** (16 - u)
                    size = 1
                    while ratio * size * size < n:
                        size *= 2
                    if size > 1:
                        if sum(stats[x][1] for x in S) < 48:
                            continue
                        if size * sum(stats[x][2] for x in S) < 48 * (size - 1):
                            continue
                    yield D, tuple(sorted(S)), u, e


def projected(D, S, a, e):
    if D == 100:
        assert S == ("A1",) * 10
        return "equality"
    assert D in (8, 12)
    for prime in (2, 3):
        cap = 0
        for x in S:
            _, _, _, group, norms = data[x]
            assert prod(group) in [2, 3, 4]
            cap += max(
                norms[i]
                for i, v in enumerate(product(*(range(k) for k in group)))
                if all(t * prime % k == 0 for t, k in zip(v, group))
            )
        assert cap < 48
    c = 16 - a
    d = F(D, e)
    if c == 0:
        assert d != 1
        return "index"
    # All cosets on the root span, followed by every possible even norm
    # from 4 until the projected norm reaches at least two.
    vals = {F(0)}
    for x in S:
        vals = {y + F(w, 12) for y in vals for w in data[x][-1]}
    sizes = sorted({m - y for y in vals for m in (4, 6, 8) if 0 < m - y <= 2})
    assert max(vals) < 6
    if c == 1:
        assert 0 < d < 2 and d not in sizes
        return "line"
    if c == 2:
        assert d <= 1
        for x in sizes:
            if 3 * x * x > 4 * d:
                continue
            upper = d / x + x / 4
            assert upper < 2
            assert all(x * y < d for y in sizes if x <= y <= upper)
        return "plane"
    assert c == 3 and S == ("D7", "E6") and d == F(2, 3)
    x, y = sizes[:2]
    assert x == F(11, 12) and x**3 <= 2 * d < y**3
    assert F(4, 3) * d / x < (y - x / 4) ** 2
    assert d / (x * x * F(3, 4)) + x / 2 < y
    for p, q, r in product(range(-5, 6), repeat=3):
        assert 11**3 + 2 * p * q * r - 11 * (p * p + q * q + r * r) != 12**3 * d
    return "space"


if __name__ == "__main__":
    rows = list(systems())
    assert len(rows) == len(set(rows)) == 15
    counts = Counter()
    for rec in sorted(rows):
        reason = projected(*rec)
        counts[reason] += 1
        print(rec[0], *rec[1], reason)
    print(dict(counts))
    assert counts["equality"] == 1
