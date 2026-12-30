"""Angular bounds for classes forming the edges of a graph. Python 3.10+."""

from fractions import Fraction as Q
from math import comb
from functools import lru_cache

# Each triple gives upper hundredths of squared offset h, population K,
# neighbor population B. Zero for B leaves it unrestricted. The two
# 50 endpoints split the open interval below 1/2 from the singleton.
ROWS = [
    [(400, 1, 0)],
    [(50, 2, 0), (50, 2, 0), (400, 2, 0)],
    [(50, 6, 0), (50, 4, 0), (400, 5, 0)],
    [(50, 12, 0), (50, 11, 0), (400, 11, 0)],
    [(50, 24, 0), (50, 21, 0), (400, 19, 0)],
    [(50, 45, 0), (50, 32, 0), (400, 31, 0)],
    [
        (25, 75, 106),
        (35, 66, 149),
        (43, 61, 163),
        (46, 56, 169),
        (50, 55, 180),
        (50, 50, 189),
        (400, 51, 0),
    ],
    [
        (25, 121, 77),
        (32, 108, 95),
        (40, 99, 107),
        (45, 91, 112),
        (50, 87, 123),
        (50, 84, 128),
        (54, 82, 134),
        (60, 75, 143),
        (65, 69, 150),
        (73, 66, 158),
        (85, 60, 172),
        (100, 58, 178),
        (400, 57, 205),
    ],
    [
        (40, 198, 73),
        (45, 139, 76),
        (50, 130, 84),
        (50, 122, 88),
        (65, 116, 98),
        (80, 94, 105),
        (100, 82, 110),
        (400, 76, 122),
    ],
]
SCALE = 10**9
HALF = Q(1, 2)


def types():
    for d, rows in enumerate(ROWS):
        lo = Q(1, 16)
        for H, K, B in rows:
            hi = Q(H, 100)
            assert lo <= hi and 1 <= K and B >= 0
            if d == 0:
                lo = Q(4)
            assert hi <= HALF or lo >= HALF
            side = int(hi > HALF) - int(lo < HALF)
            yield d, side, lo, hi, K, B
            lo = hi
        assert lo == 4


def tests():
    """Intervals of h for bounds K, with an open lower endpoint if flagged."""
    yield 6, True, Q(5, 44), Q(3), False, 73
    for d, side, lo, hi, K, B in types():
        if B:
            yield 15 - d, True, 1 / (4 * hi), Q(3), hi == HALF and side < 0, B
        if B == 73:
            continue
        if d < 2:
            assert K >= d + 1
        elif d == 7 and not side:
            assert K >= 84  # mid.py
        else:
            yield d, False, lo, min(hi, Q(3)), lo == HALF and side > 0, K


def pieces(d, odd, lo, hi, strict, K):
    """Split at antipodal and integer cap thresholds. Keep the left limit at jumps."""
    values = list(map(Q, [-3, -2, -1, 0, 1, 2])) + ([HALF] if odd else [])
    jumps = [2 + t / 2 for t in values] + [Q(4 + 2 * i, 1 + 5 * i) for i in range(1, 8)]

    def cut(l, r, opened):
        ts = [t for t in values if 2 + t / 2 > l or (not opened and 2 + t / 2 == l)]
        cap = None
        if Q(-2) in ts and l >= HALF:
            v = (4 - l) / (5 * l - 2)
            cap = v.numerator // v.denominator - int(opened and v.denominator == 1)
        return d, tuple(ts), cap, l, r, K

    if not strict and (lo in jumps or lo == hi):
        yield cut(lo, lo, False)
        strict = True
    for r in sorted(set([hi] + [x for x in jumps if lo < x < hi])):
        if r > lo:
            yield cut(lo, r, strict)
            lo = r
            strict = True


def times(v, a, b):
    # multiply by a + b z
    return [v[0] * a] + [v[j] * a + v[j - 1] * b for j in range(1, len(v))] + [v[-1] * b]


@lru_cache(maxsize=256)
def hom(d, t, lo, hi, m):
    """Rows for (1+z)^m Z_j((L+R z)/(1+z)), divided by binomial coefficients."""
    x = (t - lo) / (4 - lo)
    y = (t - hi) / (4 - hi)
    prev = [Q(1)]
    cur = [x, y]

    def finish(v):
        while len(v) < m + 1:
            v = times(v, 1, 1)
        return [v[i] / comb(m, i) for i in range(m + 1)]

    mat = [finish(prev), finish(cur)]
    for j in range(1, m):
        a = times(cur, x, y)
        b = times(times(prev, 1, 1), 1, 1)
        prev, cur = (
            cur,
            [((2 * j + d - 2) * u - j * v) / (j + d - 2) for u, v in zip(a, b, strict=True)],
        )
        mat.append(finish(cur))
    return list(zip(*mat, strict=True))


def check_one(piece, coeff):
    d, ts, cap, l, r, K = piece
    assert len(coeff) >= 2 and all(type(x) is int and x >= 0 for x in coeff)
    penalty = coeff[-1]
    assert cap is not None or not penalty
    assert sum(coeff[:-1]) + (cap or 0) * penalty < SCALE * K
    for t in ts:
        for row in hom(d, t, l, r, len(coeff) - 1):
            value = SCALE + sum(x * y for x, y in zip(row[1:], coeff[:-1], strict=True))
            assert value <= (penalty if t == -2 else 0)


def half_pieces(piece):
    d, ts, cap, l, r, K = piece
    assert r > l
    return [(d, ts, cap, l, (l + r) / 2, K), (d, ts, cap, (l + r) / 2, r, K)]
