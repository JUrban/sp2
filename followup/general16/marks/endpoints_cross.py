"""Integer comparison with the four-term cap lower bound. Standard library only."""

from functools import cache
from fractions import Fraction as F
import sys
from check import table, annulus

sys.path.insert(0, str(annulus / "wide"))
import ends_cross as e

e.rows[:] = table()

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
def price(lo, hi, n, r):
    if lo <= 0:
        return 0
    # Wide boxes can give a cap parameter enclosure reaching one.
    a, b = e.lower(F(lo, n)), e.lower(F(hi, n)) + F(1, 10**12)
    radius = F(r, 10)
    if 2 - max(0, radius - b, a - radius) ** 2 >= 2 * a * radius:
        return 0
    # area includes a factor of 2160 and units of 10^-15.
    return int(e.area(F(lo, n), F(hi, n), F(r, 10)) / 500)


def verify(a, b, c, d, n, j, depth=0):
    if c > b + 8 * n and j or a > d:
        return 0
    if c > b + 4 * n and (c - b - 4 * n) ** 2 > 16 * b * n:
        return 0
    target = 0
    if 4 * a >= 47 * n:
        target += max(0, e.rect(a, b, c, d, n))
    if d <= 16 * n:
        target += (2 - j) * max(0, e.rect(c, d, a, b, n))
    if target <= 0:
        return 1
    paid = 0
    for p, r, w in prices:
        k = p - 4 * j
        vals = [4 * x + k * (y - x) + k * (k - 4) * n for x in (a, b) for y in (c, d)]
        paid += w * price(min(vals), max(vals), 4 * n, r)
        if paid >= target:
            return 1
    assert depth < 22, (a, b, c, d, n, j, paid, target)
    return sum(
        verify(u, v, l, h, 2 * n, j, depth + 1)
        for u, v in set([(2 * a, a + b), (a + b, 2 * b)])
        for l, h in [(2 * c, c + d), (c + d, 2 * d)]
    )


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert sum(w for _, _, w in prices) == 549
    for j in (1, 0):
        starts = [(k * 16, k * 16) for k in range(4 + 4 * j, 11, 2)] + [
            (k, k + 1) for k in range(188, 256)
        ]
        count = 0
        for a, b in starts:
            for c in range(188, 256):
                if j and a == 128 and c >= 196:
                    continue
                count += verify(a, b, c, c + 1, 16, j)
            if a >= 188:
                for c in range(256, 576, 4):
                    count += verify(a, b, c, c + 4, 16, j)
        print("Case", j, "passed on", count, "pieces", flush=True)


if __name__ == "__main__":
    main()
