"""Arithmetic and design checks for orthant.tex. No external package."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations as choose, product


def trace(r):
    for d, kind in [(2 * r * (r - 1) + 1, 0), (r * (2 * r - 1), 1)]:
        n = Q(4 * d * r * (r - 1), (2 * r - 1) ** 2 - d)
        assert n == Q(d * (d - 1), r * (r - 1)) + kind
        x = n * (d + 2 * r - 1) / (2 * d)
        y = n * (2 * r - 1) / (2 * d)
        assert x**2 + (d - 1) * y**2 == n * (r * (r - 1) + x)
        assert x + (d - 1) * y == r * n
        assert 2 * (x - y) == n
        L = 2 * (y + 1 - r)
        common = L**2 / (2 * x)
        assert common == (Q(r + 1, r) if kind else 1)
        square = y / (L - common)
        assert square == (Q(2 * r * r, 2 * r * r + r - 1) if kind else 1)
        assert (r / square).denominator > 1 if kind else r / square == r
        if r == 3 and kind:
            print("35 bound", x, y, L, common, "squared entry", square, "support", r / square)


def check_sums():
    assert 15 * Q(77, 3) - 315 == 70
    for x in [Q(21), Q(77, 3)]:
        assert x * x + (105 - x) ** 2 / 14 == 210 + 35 * x
    root = Q(1732, 1000)
    assert root * root < 3
    assert min(4 * root - 2 + 4 * Q(13, 10), 4 + 4 * root + Q(13, 10), 18 - 6 * Q(13, 10)) > 10
    # 5/3 - 2/sqrt(3) < 15/29.
    assert (Q(5, 3) - Q(15, 29)) ** 2 < Q(4, 3)
    cases = Counter()
    for a, b, c in product(range(16), range(8), range(4)):
        k = a + b + c
        if (4 * root - 2) * a + (4 + 4 * root) * b + 18 * c > 70 or 10 * a + 7 * b > 6 * k:
            continue
        assert k <= 6 and bool(c) == bool(k)
        assert Q(21 - k, 35 - k) >= Q(15, 29)
        cases[k] += 1
    print("counts retained before testing one row without unit entries", sorted(cases.items()))
    for t in (Q(3, 5), Q(1)):
        assert t + 1 / (4 * t) <= Q(5, 4)
        assert 2 * t + 1 / (2 * t) <= Q(5, 2)
    for t in (Q(1, 2), Q(1)):
        assert t + 1 / (2 * t) <= Q(3, 2)
    c = Q(7, 10)
    assert c * c < Q(1, 2) and c * c * (1 + c) > 2 * (1 - c)


def design(d, r, B):
    assert len(B) * r * (r - 1) == d * (d - 1)
    assert all(len(b) == r for b in B)
    assert Counter(frozenset(p) for b in B for p in choose(b, 2)) == Counter(
        frozenset(p) for p in choose(range(d), 2)
    )
    print("design", d, r, "blocks", len(B))


def hyperoval(m, polynomial):
    q = 1 << m

    def mul(x, y):
        a = 0
        while y:
            if y & 1:
                a ^= x
            y >>= 1
            x <<= 1
            if x >= q:
                x ^= polynomial
        return a

    F = range(q)
    assert all({mul(i, x) for x in F} == set(F) for i in range(1, q))
    # Affine graph of square plus the horizontal and vertical points at infinity.
    # Avoiding lines have nonzero slope and an affine intercept.
    avoid = [(a, b) for a in range(1, q) for b in F if all(mul(a, x) ^ b != mul(x, x) for x in F)]
    r = q // 2
    assert len(avoid) == r * (2 * r - 1)
    B = [
        {j for j, (a, b) in enumerate(avoid) if mul(a, x) ^ b == y}
        for x in F
        for y in F
        if mul(x, x) != y
    ]
    B += [{j for j, (a, b) in enumerate(avoid) if a == u} for u in range(1, q)]
    design(len(avoid), r, B)


if __name__ == "__main__":
    assert __debug__
    for r in range(2, 101):
        trace(r)
    check_sums()
    design(13, 3, [{(x + h) % 13 for x in b} for h in range(13) for b in [(0, 1, 4), (0, 2, 7)]])
    design(15, 3, {frozenset([x - 1, y - 1, (x ^ y) - 1]) for x, y in choose(range(1, 16), 2)})
    for m, f in [(2, 7), (3, 11), (4, 19), (5, 37)]:
        hyperoval(m, f)
    print("PASS")
