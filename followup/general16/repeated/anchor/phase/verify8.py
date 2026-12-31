"""Integer audit for the E8 part. Standard library only, no input translation.
The coordinates R, simple, dual, b are double lattice vectors.
"""

from collections import Counter
from itertools import product
import json, lzma
from pathlib import Path
from fractions import Fraction

scale = 10**9


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def inner(x, y):
    s = dot(x, y)
    assert s % 4 == 0
    return s // 4


def lattice(x):
    return len(x) == 8 and sum(x) % 4 == 0 and len(set(a % 2 for a in x)) == 1


simple = [
    (1, -1, -1, -1, -1, -1, -1, 1),
    (2, 2, 0, 0, 0, 0, 0, 0),
] + [tuple(2 * ((j == i + 1) - (j == i)) for j in range(8)) for i in range(6)]
dual = [
    (0, 0, 0, 0, 0, 0, 0, 4),
    (1, 1, 1, 1, 1, 1, 1, 5),
    (-1, 1, 1, 1, 1, 1, 1, 7),
    (0, 0, 2, 2, 2, 2, 2, 10),
    (0, 0, 0, 2, 2, 2, 2, 8),
    (0, 0, 0, 0, 2, 2, 2, 6),
    (0, 0, 0, 0, 0, 2, 2, 4),
    (0, 0, 0, 0, 0, 0, 2, 2),
]
marks = (2, 3, 4, 6, 5, 4, 3, 2)


def linear(B, c):
    assert len(c) == 8
    return tuple(dot(x, c) for x in zip(*B))


def norm(n, v=()):
    if len(v) == 8:
        if n == 0 and lattice(v):
            yield v
    elif n >= 0:
        for s in range(-2, 3):
            yield from norm(n - s * s, v + (s,))


R = list(norm(8))
assert len(R) == 240 and linear(simple, marks) in R
assert all(lattice(v) for v in dual) and all(v in R for v in simple)
assert all(inner(x, y) == (i == j) for i, x in enumerate(simple) for j, y in enumerate(dual))


def expected(k):
    for t in product(*(range(1 + k // a) for a in marks)):
        if dot(t, marks) <= k and any(a % 2 for a in t):
            yield linear(dual, t)


def coeff(x, B):
    return sum((inner(x, y) % 2) << j for j, y in enumerate(B))


masks = [coeff(r, dual) for r in R]
funcs = [coeff(r, simple) for r in R]


def pair(u, v):
    return (u & v).bit_count() % 2


def sites(k, b):
    # Identify vertices through all affine root reflections fixing b/(2k).
    beta = coeff(b, simple)
    assert beta
    vals = [inner(r, b) for r in R]
    ref = [(d, e, (x // k) % 2) for d, e, x in zip(masks, funcs, vals) if x % k == 0]
    group = [None] * 256
    for a in range(256):
        if group[a] is not None:
            continue
        group[a] = a
        queue = [a]
        for w in queue:
            for d, e, h in ref:
                if pair(e, w) == h:
                    continue
                z = w ^ d
                assert pair(beta, z) == pair(beta, a)
                if group[z] is None:
                    group[z] = a
                    queue.append(z)
                else:
                    assert group[z] == a
    goal = Counter((group[i], p) for i in range(256) for p in range(pair(beta, i), 2 * k, 2))
    assert sum(goal.values()) == 256 * k
    return beta, group, vals, goal


def check(k, b, shift, rows):
    beta, group, vals, goal = sites(k, b)
    got = Counter()
    pay = 0
    for a, p, projection, v, c in rows:
        assert type(a) == type(p) == type(c) == type(projection) == int
        assert 0 <= a < 256 and 0 <= p < 2 * k and pair(beta, a) == p % 2
        assert len(v) == 8 and all(type(y) == int for y in v)
        assert c > 0 and projection in (0, 1)
        den = dot(v, v) if projection else 1
        assert den > 0
        pay += c * den
        got[group[a], p] += 16 * c * den
        for r, u, w, x in zip(R, masks, funcs, vals):
            h = (p + k * (1 + pair(a, w)) - x) % (2 * k)
            state = group[a ^ u], h
            assert state in goal
            t = dot(r, v)
            weight = 2 * max(0, t) ** 2 if projection else 1 + (t > 0) - (t < 0)
            got[state] += c * weight
    for (a, p), n in goal.items():
        if (p + shift) % (2 * k) <= k:
            assert got[a, p] >= n * scale, (k, b, shift, a, p, n * scale - got[a, p])
    assert 5 * pay < 4 * k * scale
    return Fraction(pay, k * scale)


def run():
    with lzma.open(Path(__file__).with_name("eight.json.xz"), "rt") as f:
        data = json.load(f)
    known = {(k, tuple(b), sh): rows for k, b, sh, rows in data}
    assert len(known) == len(data)
    for k in (4, 8):
        scores = []
        total = 0
        for b in expected(k):
            for sh in (0, 1):
                rows = known.pop((k, b, sh))
                scores.append(check(k, b, sh, rows))
                total += len(rows)
        print(
            "order",
            k,
            "tests",
            len(scores),
            "weighted inequalities",
            total,
            "max relative bound",
            max(scores),
        )
    assert not known
    print("E8 fraction strictly below 1/20")


if __name__ == "__main__":
    run()
