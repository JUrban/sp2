"""The complete one-block character table needed for the finite inequality.
Use Python 3.10+ and assertions. No input tables or solver.
"""

from itertools import combinations_with_replacement
from math import prod
from collections import Counter


def values():
    # axis, within-block root, even word, odd word, all-ones phase
    for s in (-1, 1):
        for a in (-1, 1):
            yield 16 * s, 112, 128 * a, 128 * a * s, 1
    for k in range(1, 8):
        v = 8 - 2 * k
        yield 2 * v, 2 * (v * v - 8), 0, 0, (-1) ** k
    for a in (-1, 1):
        yield 0, 0, 16 * a, 0, 1
        yield 0, 0, 0, 16 * a, -1


def direct():
    ans = Counter()
    for half in range(2):
        for mask in range(256):
            for carry in range(2):
                y = [half + 2 * ((mask >> i) & 1) + 4 * carry * (i == 0) for i in range(8)]
                # y denotes twice the frequency parameter
                z = [(1, 0, -1, 0)[t % 4] for t in y]
                v = 2 * sum(z)
                c = 2 * (sum(z) ** 2 - sum(t * t for t in z))
                # twice each product of 128 and eight cosines or eight sines
                if half:
                    u = 16 * prod((1, -1, -1, 1)[(t // 2) % 4] for t in y)
                    w = 16 * prod((1, 1, -1, -1)[(t // 2) % 4] for t in y)
                else:
                    u = 256 * prod((1, 0, -1, 0)[(t // 2) % 4] for t in y)
                    w = 256 * prod((0, 1, 0, -1)[(t // 2) % 4] for t in y)
                ans[v, c, (u + w) // 2, (u - w) // 2, (-1) ** (sum(y) // 2)] += 1
    return ans


def compare(x, y):
    v, c, a, w, t = x
    V, C, A, W, T = y
    # Three times the transform on the quotient.
    g = 1536 + 48 * (a + A + v * V + c + C) + 6 * (v * W + w * V) + 8 * (1 - t * T) * (c + C)
    if abs(a) == 128 and a == A:
        alpha = a // 128
        beta = v * V // 256
        g -= 3 * 4096 * (4 * (alpha == beta == 1) + alpha * beta)
        assert not g
    assert g >= 0, (x, y, g)
    return g


if __name__ == "__main__":
    table = list(values())
    assert len(table) == len(set(table)) == 15
    a = direct()
    assert a.keys() == set(table) and sum(a.values()) == 1024
    b = Counter(compare(x, y) for x, y in combinations_with_replacement(table, 2))
    print("one-block states", sum(a.values()), "types", len(a))
    print(
        "comparisons",
        sum(b.values()),
        "zero",
        b[0],
        "smallest positive triple value",
        min(k for k in b if k),
    )
