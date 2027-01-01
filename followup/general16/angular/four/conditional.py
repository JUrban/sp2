"""Separate exact inequalities on ordered marginals of angular moment tables.

The fixed-product test and the cap test both work for arbitrary codes. No
assumption that a code has a prescribed set of inner products is made.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from integral import read
import sys


def marks(T, b):
    # Return the Gram determinant and its adjugate for 1, 2 or 3 anchors,
    # after multiplying their Gram by b.
    if len(T) == 0:
        return b, [[1]]
    if len(T) == 1:
        (x,) = T
        return b * b - x * x, [[b, -x], [-x, b]]
    x, y, z = T
    A, B, C = b * b - z * z, b * b - y * y, b * b - x * x
    D, E, H = y * z - b * x, x * z - b * y, x * y - b * z
    return b * A + x * D + y * E, [[A, D, E], [D, B, H], [E, H, C]]


def test(path, k, height=2):
    N, b, t, Q = read(path)
    a = k * (k - 1) // 2
    data = {}
    for z, w in Q.items():
        anchor, label = z[:a], z[a : a + k]
        data.setdefault(anchor, Counter())[label] += w
    directions = [p for p in product(range(-height, height + 1), repeat=k) if 1 in p or -1 in p]
    fails, caps = [], []
    for I, R in data.items():
        if k == 3 and I != tuple(sorted(I)):
            continue  # other orders occur by symmetry
        T = tuple(t[i] for i in I)
        det, A = marks(T, b)
        assert det > 0
        h = sum(R.values())
        r = [tuple(t[i] for i in p) for p in R]
        w = list(R.values())
        for p, c in zip(r, w):
            u = sum(x * y * z for x, row in zip(p, A) for y, z in zip(p, row))
            den = b * det
            assert 0 <= u < den
            if 2 * u > den:
                max_n = den // (2 * u - den)
                value = F((N - k) * c, h)
                if value > max_n:
                    fails.append((value / max_n, T, p, value, max_n))
        for d in directions:
            length = b * sum(x * x for x in d) + 2 * sum(
                v * d[i] * d[j] for v, (i, j) in zip(T, ((0, 1), (0, 2), (1, 2)))
            )
            den = b * length
            assert den > 0
            total = sum(
                c * max(0, 2 * max(0, sum(x * y for x, y in zip(p, d))) ** 2 - den)
                for p, c in zip(r, w)
            )
            if (N - k) * total > h * den:
                caps.append((F((N - k) * total, h * den), T, d))
    return sorted(fails, reverse=True), sorted(caps, reverse=True)


def display(f, k):
    fails, caps = test(f, k)

    def report(R):
        if not R:
            return "0"
        x, *v = R[0]
        return f"{len(R)}  max at {tuple(v[:2])}  ratio in [{x * 10000 // 1}/10000, {x * 10000 // 1 + 1}/10000)"

    print(f, k, "marks   cells", report(fails), "  caps", report(caps))
    if fails:
        print("  conditional mean", fails[0][-2], "limit", fails[0][-1])


if __name__ == "__main__":
    for f in sys.argv[1:]:
        for k in (2, 3):
            display(f, k)
