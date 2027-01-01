"""Integer proof for long shifts in the fundamental E8 alcove.

Requires Python 3, with assertions enabled. No data input or solver.
"""

from itertools import product, combinations
from functools import lru_cache
import sys

if not __debug__:
    sys.exit("Run with assertions enabled")


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


# Twice the roots and fundamental weights. One representative per axis.
def vec(i):
    return tuple(int(i == j) for j in range(8))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def scale(c, x):
    return tuple(c * a for a in x)


R = [scale(2, sub(vec(i), scale(c, vec(j)))) for i, j in combinations(range(8), 2) for c in (-1, 1)]
R.extend(x for x in product((1, -1), repeat=8) if x[7] == 1 and sum(x) % 4 == 0)
assert len(R) == 120
A = [(1,) + (-1,) * 6 + (1,), (2, 2) + (0,) * 6] + [
    scale(2, sub(vec(i + 1), vec(i))) for i in range(6)
]
D = [(0,) * 7 + (4,), (1,) * 7 + (5,), (-1,) + (1,) * 6 + (7,)]
D.extend([(0,) * (2 + i) + (2,) * (5 - i) + (10 - 2 * i,) for i in range(5)])
assert all(dot(x, y) == 4 * (i == j) for i, x in enumerate(A) for j, y in enumerate(D))
marks = [2, 3, 4, 6, 5, 4, 3, 2]
assert tuple(sum(m * x[j] for m, x in zip(marks, A)) for j in range(8)) in R
# Orient the roots to be nonnegative throughout the alcove.
R = [r if sum(dot(r, w) for w in D) > 0 else scale(-1, r) for r in R]
assert all(0 <= dot(r, w) <= 4 * m and dot(r, w) % 4 == 0 for r in R for w, m in zip(D, marks))
C = [[i for i, r in enumerate(R) if dot(r, D[j]) % 8 == 4] for j in (0, -1)]
assert [len(x) for x in C] == [64, 56]

N = 120 * 2**40
V = [(0,) * 8] + [scale(N // (2 * m), x) for m, x in zip(marks, D)]


@lru_cache(maxsize=16384)
def stats(x):
    t = [dot(r, x) for r in R]
    assert 0 <= min(t) and max(t) <= 2 * N
    return dot(x, x), [min(y, 2 * N - y) for y in t]


def ok(s, k):
    t = sorted(s)[-k:]
    return all(x + y >= N for x, y in zip(t, t[::-1]))


@lru_cache(maxsize=16384)
def dist(x, y):
    v = sub(x, y)
    return dot(v, v)


counts = [0] * 4
deepest = 0


def check(W, d):
    global deepest
    deepest = max(d, deepest)
    assert d <= 40
    T = [stats(x) for x in W]
    if max(s for s, _ in T) * 625 <= 324 * N**2:
        counts[0] += 1
        return
    m = list(map(min, zip(*(t for _, t in T))))
    if ok(m, 81):
        counts[1] += 1
        return
    for i, c in enumerate(C):
        if ok([m[j] for j in c], 54):
            counts[2 + i] += 1
            return
    a, b = max(
        ((i, j) for i in range(9) for j in range(i)), key=lambda ij: dist(W[ij[0]], W[ij[1]])
    )
    p = tuple((u + v) // 2 for u, v in zip(W[a], W[b]))
    assert tuple(u + v for u, v in zip(W[a], W[b])) == scale(2, p)
    for i in (a, b):
        check(W[:i] + [p] + W[i + 1 :], d + 1)


if __name__ == "__main__":
    check(V, 0)
    print("Maximum depth", deepest)
    print("Leaves at norm <= 18/25, all roots, first color, second color")
    print(*counts)
    print("Total leaves", sum(counts))
