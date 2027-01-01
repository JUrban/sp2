"""Two integral counterexamples and their exact fractional cover.
All site coordinates in the two examples are doubled.
"""

from fractions import Fraction as Q
from itertools import combinations
from functools import reduce
from operator import xor
from collections import Counter

if not __debug__:
    raise RuntimeError("Enable assertions")


def syndrome(x):
    return reduce(xor, (j for j, t in enumerate(x) if (t // 2) % 2), 0)


def grid(x):
    return sum(x) % 4 == 0 and any(
        all((t - x[0] - (j & k).bit_count()) % 2 == 0 for j, t in enumerate(x)) for k in range(16)
    )


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def add(*xs):
    return tuple(map(sum, zip(*xs)))


def layer(par, code, N):
    x = [0] * 16

    def visit(i, h, t, s):
        if i == 16:
            if h == 0 and t % 4 == 0 and s == code:
                yield tuple(x)
            return
        for u in range(-4 + (i % 2 == par), 5, 2):
            if u * u <= h:
                x[i] = u
                yield from visit(i + 1, h - u * u, t + u, s ^ (i if (u // 2) % 2 else 0))

    yield from visit(0, 4 * N, 0, 0)


def sites():
    R = list(layer(0, 0, 2)) + list(layer(1, 0, 2))
    E = list(layer(0, 0, 4))
    Y = list(layer(1, 1, 3))
    C = Y + list(layer(0, 1, 3))
    S = []
    for i in range(0, 16, 2):
        for j in (-2, 2):
            for k in (-2, 2):
                v = [0] * 16
                v[i], v[i + 1] = j, k
                S.append(tuple(v))
    assert len(R) == len(S) == 32 and len(C) == 512 and len(Y) == 256 and len(E) == 1920
    axes = [tuple(v if j == i else 0 for j in range(16)) for i in range(1, 16, 2) for v in (-4, 4)]
    split = R[:16] + Y + E + axes
    r = R[0]
    T = [s for s in S if dot(r, s) == -2]
    assert len(T) == 16
    J = [y for y in C if max(dot(y, x) for x in [r] + T) <= 2]
    K = [
        add(s, x, z)
        for s in T
        for x, z in combinations([q for q in R if q != r and dot(q, s) == -2], 2)
    ]
    assert (len(J), len(K)) == (256, 1680)
    return split, [r] + T + J + K


def verify(X):
    assert all(grid(v) for v in X)
    n = [dot(v, v) // 4 for v in X]
    assert set(n) == {2, 3, 4}
    p = sum(all(t % 2 == x[0] % 2 for t in x) and syndrome(x) == 0 for j, x in zip(n, X) if j == 4)
    h = [0, n.count(2), n.count(3), p, n.count(4) - p]
    for i, x in enumerate(X):
        for j in range(i):
            assert 2 * dot(x, X[j]) <= 4 * (n[i] + n[j] - 4)
    print("counts", h, "pairs", len(X) * (len(X) - 1) // 2)
    return h


def proof():
    F, L = map(verify, sites())
    assert F == [0, 16, 256, 16, 1920]
    assert L == [0, 17, 256, 0, 1680]
    tables = [[1, 0, 0, 4320, 0], [1, 0, 0, Q(4320, 13), Q(51840, 13)], [0, 32, 0, 0, 3840], F, L]
    weights = [Q(11, 141), Q(130, 141), Q(690, 47), Q(10800, 47), Q(480, 47)]
    rows = [sum(i * j for i, j in zip(c, weights)) for c in zip(*tables)]
    assert rows == [1, 4320, 61440, 4320, 518400]
    assert sum(weights) == Q(12017, 47)
    print("covered positions", *(int(c) for c in rows))
    print("total cost", sum(weights), "gap ratio", 256 / sum(weights))
    print("PASS")


if __name__ == "__main__":
    proof()
