"""Exact sign restrictions by clipping a simplex times a segment."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd


def box(a, b):
    # A vertex has six h coordinates, t and a common denominator.
    # Label with a bit for each tight bounding hyperplane.
    V = {}
    for j in range(7):
        for x in set((a, b)):
            key = (300,) * j + (-300,) * (6 - j) + (x, 100)
            V[key] = 127 - (1 << j) + 128 * (x == a) + 256 * (x == b)
    return V


def cut(V, L, bit, equal=False):
    """Intersect with L = 0 or L <= 0. Keep just the vertices."""
    d = {v: sum(x * y for x, y in zip(v, L)) for v in V}
    inner = [u for u in V if d[u] < 0]
    outer = [u for u in V if d[u] > 0]
    if not outer and not equal:
        return V
    W = {v: bits | bit for v, bits in V.items() if not d[v]}
    if not equal:
        W.update((v, V[v]) for v in inner)
    for u, v in product(inner, outer):
        bits = V[u] & V[v]
        # An edge iff no third vertex is on all the shared faces.
        if sum((m & bits) == bits for m in V.values()) > 2:
            continue
        w = tuple(d[v] * x - d[u] * y for x, y in zip(u, v))
        n = gcd(*w)
        W[tuple(x // n for x in w)] = bits | bit
    return W


def enumerate_cells(weights, a, b):
    words = [s for s in product((-1, 1), repeat=6) if s.count(-1) in weights]
    # Shuffle deterministically to cut down the number of intermediate faces.
    words = sorted(words, key=lambda s: sum(x * y for x, y in zip(s, (1, 41, 9, 83, 133, 77))) % 47)
    levels = (-2, 0, 2, 4, 8) if a == -200 else (-2, 0, 2, 4)

    def visit(V, i):
        if not V:
            return
        if i == len(words):
            yield V
            return
        s = words[i] + (-1,)
        bit = 1 << (9 + 2 * i)
        #  -8 <= sign sum - t <= -17/5
        W = cut(V, tuple(-x for x in s) + (-8,), bit)
        W = cut(W, tuple(5 * x for x in s) + (17,), bit * 2)
        yield from visit(W, i + 1)
        for t in levels:
            yield from visit(cut(V, s + (-t,), bit, True), i + 1)

    yield from visit(box(a, b), 0)


def classify(G):
    # For variable t, each allowed row is a point or lies on an affine
    # segment. Checking the same signed template on every vertex suffices.
    lo = min(x[6] for x in G)
    hi = max(x[6] for x in G)
    if lo == hi == 2:
        return "integer"
    if lo == hi and lo in (Q(7, 3), Q(8, 3)) and len(G) == 1:
        if all((3 * y).denominator == 1 and y.denominator == 3 for y in G[0][:6]):
            return "thirds"

    def fits(fn):
        columns = sorted(tuple(fn(x[6])[i] for x in G) for i in range(6))
        return sorted(tuple(abs(x[i]) for x in G) for i in range(6)) == columns and all(
            min(x[i] for x in G) * max(x[i] for x in G) >= 0 for i in range(6)
        )

    if fits(lambda t: [t] + [0] * 5):
        return "single"
    if lo >= Q(27, 10):
        if fits(lambda t: [t - 2] + [0] * 5):
            return "short"
        if fits(lambda t: [t - 1, 1] + [0] * 4):
            return "double"
    if lo >= Q(34, 15) and all(all(h == -x[-1] / 4 for h in x[:6]) for x in G):
        return "uniform"
    if hi <= 2 and fits(lambda t: [(t + 2) / 4] * 6):
        return "large"
    if lo >= Q(13, 5) and fits(lambda t: [(t + 1) / 4] * 5 + [(3 - t) / 4]):
        return "five"
    if lo >= Q(61, 30) and fits(lambda t: [t, Q(2, 3)] + [Q(1, 3)] * 4):
        return "mixed"
    raise AssertionError(G)


def check():
    for weights in [(0, 2, 5), (0, 2, 4, 6)]:
        for a, b in [(-200, -200), (-100, -100), (0, 0), (100, 100), (200, 200), (170, 283)]:
            count = Counter()
            total = 0
            for V in enumerate_cells(weights, a, b):
                total += 1
                G = [tuple(Q(h, x[-1]) for h in x[:-1]) for x in V]
                # Independent lower bounds on squared coordinate magnitudes.
                f = [max(0, min(s), -max(s)) for s in zip(*G)]
                if 2 * sum(u * u for u in f[:6]) + f[6] * f[6] > 16:
                    continue
                if a == b:
                    assert len(G) == 1
                    h = G[0]
                    assert (2 * h[0]).denominator == 1 and all(
                        (v - h[0]).denominator == 1 for v in h[:6]
                    )
                    count["regular"] += 1
                else:
                    name = classify(G)
                    if len(weights) == 4:
                        assert name in {"integer", "single", "short", "double"}
                    count[name] += 1
            print(weights, a, b, "leaves", total, dict(sorted(count.items())), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
