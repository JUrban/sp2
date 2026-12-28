"""Exclude all rows in the nine bands, classify surviving rows in ten bands."""

from itertools import combinations_with_replacement
from math import comb
from fractions import Fraction as Q
from collections import Counter

if not __debug__:
    raise RuntimeError("Enable assertions")

# Units of .0001. First two facet distances in band zero.
scale = 10**4
bands = [
    (10000, 10008),
    (15892, 16108),
    (19992, 20018),
    (21242, 21258),
    (23992, 24008),
    (24992, 25008),
    (28092, 28408),
    (30992, 31208),
    (36792, 40008),
]
wide = bands[:1] + [(10041, 10049), (15600, 16108)] + bands[2:]


def initialize(current):
    global t, totals
    t = [(20000 - b, 20002 - a) for a, b in current]
    totals = [(8 * (31250 - b - 10), 8 * (31250 - a + 10)) for a, b in current]


energy = (19977 * scale, 20023 * scale)


def exclude(row, L, H):
    # For any lambda, optimize z^2-lambda*z on each interval and
    # lambda*S-S^2/17 on [L,H].
    box = [(n, t[i][0], t[i][1]) for i, n in Counter(row).items()]
    for w in set(Q(a + b) for n, a, b in box) | {Q(L + H, 17)}:
        low = 0
        high = 0
        for n, a, b in box:
            x = min(b, max(a, w / 2))
            low += n * x * (x - w)
            high += n * max(a * (a - w), b * (b - w))
        z = min(H, max(L, 17 * w / 2))
        low += min(L * (w - Q(L, 17)), H * (w - Q(H, 17)))
        high += z * (w - Q(z, 17))
        if high < energy[0] or low > energy[1]:
            return True
    return False


def run(current):
    initialize(current)
    left = []
    tested = live = cases = 0
    bounds = [(l, h, max(0, l, -h) ** 2, max(l * l, h * h)) for l, h in t]
    for v in combinations_with_replacement(range(len(t)), 14):
        tested += 1
        row = (0, 0) + v
        l, h, a, b = map(sum, zip(*(bounds[i] for i in row)))
        if (
            17 * a - max(l * l, h * h) > 17 * energy[1]
            or 17 * b - max(0, l, -h) ** 2 < 17 * energy[0]
        ):
            continue
        live += 1
        for j, (u, w) in enumerate(totals):
            L = max(l, u)
            H = min(h, w)
            if L > H:
                continue
            cases += 1
            if not exclude(row, L, H):
                left.append((row, current[j]))
    assert tested == comb(len(current) + 13, 14)
    expected = (
        [((0, 0) + (2,) * 8 + (3,) * 3 + (4,) * 3, (24992, 25008))] if current == wide else []
    )
    assert left == expected, left
    print("Multisets", tested, "coarse survivors", live, "interval pairs tested", cases)
    print("PASS. Rows left", left)


if __name__ == "__main__":
    run(bands)
    run(wide)
