"""Verify the strengthened one-test bound on E8 + E8. Integer arithmetic."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
import sys, json, lzma

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
from verify8 import check, expected, sites, masks, funcs, R, pair, scale, dot, inner

limit = Fraction(39, 50)
special = (0, 0, 0, 0, 2, 2, 2, 6)


def read(name):
    with lzma.open(here / (name + ".json.xz"), "rt") as f:
        return json.load(f)


def single():
    def table(raw):
        a = {(k, tuple(b), s): rows for k, b, s, rows in raw}
        assert len(a) == len(raw)
        return a

    known = table(read("../eight"))
    extra = table(read("extra"))
    assert extra.keys() <= known.keys()
    known.update(extra)
    print("single tests", len(known), "updated", len(extra), "rows", sum(map(len, known.values())))
    for k in (8, 4):
        all_scores = []
        for b in expected(k):
            b = tuple(b)
            scores = tuple(check(k, b, s, known.pop((k, b, s))) for s in (0, 1))
            # Every state with fewer than five consecutive phases at k=4
            # fits a length-five list of either parity of starting phase.
            if k == 8:
                assert max(scores) < limit
            else:
                assert scores[1] < limit
                if inner(b, b) % 8 == 0:
                    assert max(scores) < limit
                if b != special:
                    assert sum(scores) < 2 * limit
                print("order 4, norm", inner(b, b), *scores)
            all_scores.extend(scores)
        if k == 8:
            print("order 8 max", max(all_scores))
    assert not known


def joint():
    k = 4
    b = special
    assert b in set(map(tuple, expected(k))) and inner(b, b) == 12
    beta, group, vals, size = sites(k, b)

    def key(u, v):
        return (u, v) if u <= v else (v, u)

    goal = Counter()
    for a, m in size.items():
        for d, n in size.items():
            goal[key(a, d)] += m * n
    assert sum(goal.values()) == 1024**2
    got = Counter()
    pay = 0
    data = read("joint")
    for i, q, a, p, proj, v, c in data:
        assert all(type(x) == int for x in [i, q, a, p, proj, c] + v)
        assert 0 <= i < 256 and 0 <= q < 8 and pair(beta, i) == q % 2
        assert 0 <= a < 256 and 0 <= p < 8 and pair(beta, a) == p % 2
        assert proj in (0, 1) and len(v) == 8 and c > 0
        d = dot(v, v) if proj else 1
        assert d > 0
        pay += c * d
        fixed = (group[i], q)
        got[key(fixed, (group[a], p))] += 16 * c * d
        for r, u, w, x in zip(R, masks, funcs, vals):
            h = (p + 4 * (1 + pair(a, w)) - x) % 8
            target = key(fixed, (group[a ^ u], h))
            assert target in goal
            t = dot(r, v)
            weight = 2 * max(0, t) ** 2 if proj else 1 + (t > 0) - (t < 0)
            got[target] += c * weight
    good = 0
    for (u, v), m in goal.items():
        if (u[1] + v[1] + 3) % 8 > 4:
            continue
        assert got[u, v] >= scale * m
        good += m
    assert good == 5 * 1024**2 // 8
    ratio = Fraction(256 * pay, scale * 1024**2)
    print("joint order 4 rows", len(data), "bound", ratio)
    assert ratio < limit


if __name__ == "__main__":
    single()
    joint()
    print("product fraction below", limit / 16, "mass below", 16 * limit)
