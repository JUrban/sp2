"""Alternate rational audit. Read the type list and witnesses as data, without importing the checker."""

from ast import parse, literal_eval, Assign
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from pathlib import Path
import json


tree = parse(Path("profiles.py").read_text())
raw = next(
    literal_eval(s.value) for s in tree.body if isinstance(s, Assign) and s.targets[0].id == "ROWS"
)
half = F(1, 2)
assert len(raw) == 9


def catalog():
    for d, rows in enumerate(raw):
        a = F(4) if not d else F(1, 16)
        for H, k, b in rows:
            h = F(H, 100)
            assert a <= h <= 4 and not a < half < h
            yield d, a, h, k, b
            a = h
        assert h == 4
        if d:
            assert [x[0] for x in rows].count(50) == 2


def intervals():
    yield (6, 1, F(5, 44), F(3), False, 73)
    for d, l, h, k, b in catalog():
        if b:
            yield 15 - d, 1, F(1, 4) / h, F(3), l < h == half, b
        if not d or d == 1:
            assert k >= d + 1
        elif d == 7 and h == l == half:
            assert k >= 84
        elif b != 73:
            yield d, 0, l, min(h, F(3)), l == half < h, k


@lru_cache(maxsize=None)
def powers(d, k):
    """Power coefficients of the normalized harmonics."""
    if k == 0:
        return [F(1)]
    if k == 1:
        return [F(0), F(1)]
    a = [F(0)] + powers(d, k - 1)
    b = powers(d, k - 2) + [F(0), F(0)]
    return [((d + 2 * k - 4) * u - (k - 1) * v) / (d + k - 3) for u, v in zip(a, b, strict=True)]


def bound(p, a, b):
    # Evaluate in the Bernstein basis after x=a+(b-a)u with 0<=u<=1.
    m = len(p) - 1
    assert a <= b
    z = [
        sum(p[j] * a ** (j - i) * comb(j, i) for j in range(i, m + 1))
        * (b - a) ** i
        / F(comb(m, i))
        for i in range(m + 1)
    ]
    return max(sum(comb(h, i) * z[i] for i in range(h + 1)) for h in range(m + 1))


def leaf(d, odd, l, h, left, target, sol):
    # left specifies inclusion of the left endpoint.
    assert type(sol) is list and l <= h
    if isinstance(sol[0], list):
        assert len(sol) == 2 and l < h
        mid = (l + h) / 2
        return leaf(d, odd, l, mid, left, target, sol[0]) + leaf(
            d, odd, mid, h, True, target, sol[1]
        )
    assert len(sol) >= 2 and all(type(x) is int and x >= 0 for x in sol)
    pen = sol[-1]
    m = len(sol) - 1
    p = [F(0)] * (m + 1)
    for j, c in enumerate([10**9] + sol[:-1]):
        for i, v in enumerate(powers(d, j)):
            p[i] += v * c
    excess = 0
    for t in list(range(-3, 3)) + ([half] if odd else []):
        last = min(h, 2 + F(t, 2))
        if last < l or (last == l and not left):
            continue
        L = (t - last) / (4 - last)
        R = (t - l) / (4 - l)
        mid = (L + R) / 2
        ub = max(bound(p, L, mid), bound(p, mid, R))
        if ub > 0:
            assert t == -2 and l >= half and ub <= pen
            M = max(
                i
                for i in range(8)
                if i == 0 or (4 - l >= (5 * l - 2) * i if left else 4 - l > (5 * l - 2) * i)
            )
            excess = pen * M
    assert sum(p) + excess < (target + 1) * 10**9
    return 1


def angles():
    count = 0
    for (d, odd, l, h, opened, k), box in zip(
        intervals(), json.loads(Path("cert.json").read_text()), strict=True
    ):
        # The certificate splits at all possible changes of the allowed values.
        cuts = {F(1, 2), F(1), F(3, 2), F(2), F(5, 2), F(3)}
        if odd:
            cuts.add(F(9, 4))
        for i in range(1, 8):
            cuts.add(F(2 * i + 4, 5 * i + 1))
        spans = sorted(x for x in cuts if l < x < h) + [h]
        if (l in cuts or l == h) and not opened and l < h:
            spans.insert(0, l)
        for r, witness in zip(spans, box, strict=True):
            count += leaf(d, odd, l, r, not opened, k, witness)
            l = r
            opened = True
    print("twice subdivided angular intervals", 2 * count)


def incidence():
    table = [row for row in catalog() if row[-1] != 73]
    vals = json.loads(Path("prices.json").read_text())
    assert len(vals) == len(table)
    for r, x in zip(table, vals, strict=True):
        assert 0 <= x <= 200000 and (r[-1] or x == 0)

    # First enumerate all multisets of total cost <= 16. Test feasibility on complete multisets.
    def gen(last, room):
        for i in range(last + 1):
            d, _, r, _, _ = table[i]
            cost = d + int(r > half)
            assert cost > 0
            if room >= cost:
                yield [i], room - cost
                for g, res in gen(i, room - cost):
                    yield [i] + g, res

    total = 0
    good = 0
    for ids, left in gen(len(table) - 1, 16):
        total += 1
        top = sorted(table[i][2] for i in ids)
        low = sum(table[i][1] < half for i in ids)
        eq = sum(table[i][1] == half == table[i][2] for i in ids)
        if low > 1 or (low and eq) or (eq and left == 0):
            continue
        if len(top) > 1 and 4 * top[0] * top[1] < 1:
            continue
        good += 1
        v = 0
        for p, i in enumerate(ids):
            k, b = table[i][-2:]
            v += k * (vals[i] * b - 14600000)
            for j in ids[:p]:
                v += 2 * k * table[j][-2] * (200000 - vals[i] - vals[j])
        assert v <= 0
    print("all multisets", total, "after tests", good)


if __name__ == "__main__":
    assert __debug__
    incidence()
    angles()
