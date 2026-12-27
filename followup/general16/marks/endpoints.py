"""Bounds for low terms assigned to an incomplete progression, using Arb."""

from functools import cache
from flint import fmpq as Q, arb as A
from check import table, annulus
import sys

sys.path.insert(0, str(annulus / "average"))
import ends_primary as e

e.data[:] = table()

# Columns give four times the shift, ten times the radius and 1000 times the weight.
prices = [
    (-6, 16, 3),
    (-5, 25, 124),
    (-3, 15, 1),
    (-1, 24, 242),
    (0, 34, 69),
    (4, 25, 41),
    (4, 34, 69),
]


@cache
def area(l, h, r):
    if l <= 0:
        return A(0)
    return e.area(A(l).union(A(h)), Q(r, 10)) * 4320 * 10**9


def box(a, b, l, h, m, depth=0):
    # At the closest site squared distance is in [a,b]. One step
    # farther along the progression gives a distance squared in [l,h].
    if h < a or (m and l > b + 8):
        return 0
    if not m and l > b + 4 and (l - b - 4) ** 2 > 16 * b:
        return 0
    cost = Q(0)
    if a >= Q(47, 4):
        cost = e.bound(a, b, a + 4 - h, b + 4 - l)
    if h <= 16:
        cost += (2 - m) * e.bound(l, h, l + 4 - b, h + 4 - a)
    if not cost:
        return 1
    total = A(0)
    for i, r, w in prices:
        shift = Q(i, 4) - m
        c = 4 * shift * (shift - 1)
        low = min((1 - shift) * a, (1 - shift) * b) + min(shift * l, shift * h) + c
        top = max((1 - shift) * a, (1 - shift) * b) + max(shift * l, shift * h) + c
        total += area(low, top, r) * w
    if total > cost:
        return 1
    assert depth < 36, (a, b, l, h, m, cost, total)
    if b - a > h - l:
        x = (a + b) / 2
        return box(a, x, l, h, m, depth + 1) + box(x, b, l, h, m, depth + 1)
    x = (l + h) / 2
    return box(a, b, l, x, m, depth + 1) + box(a, b, x, h, m, depth + 1)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert sum(w for _, _, w in prices) == 549
    for m in [0, 1]:
        count = 0
        for a in range(8 if m else 4, 11, 2):
            last = 196 if m and a == 8 else 256
            for j in range(188, last):
                count += box(Q(a), Q(a), Q(j, 16), Q(j + 1, 16), m)
        print("Isolated lengths", m, count, flush=True)
        for i in range(188, 256):
            for j in range(i, 256):
                count += box(Q(i, 16), Q(i + 1, 16), Q(j, 16), Q(j + 1, 16), m)
            for j in range(16, 24 if m else 36):
                count += box(Q(i, 16), Q(i + 1, 16), Q(j), Q(j + 1), m)
        print("All endpoint inequalities for case", m, "passed on", count, "pieces", flush=True)


if __name__ == "__main__":
    main()
