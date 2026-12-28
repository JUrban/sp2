"""One more point touching a vertex of a regular 16-dimensional cross-polytope.

All inputs to this check are in the file. The coordinates called A and z in
the proof are scaled by UNIT. A sum of squares is scaled by UNIT squared.
"""

from itertools import combinations_with_replacement

if not __debug__:
    raise RuntimeError("Enable assertions")

# Bands of squared distances in units of .001.
BANDS = [
    (998, 1002),
    (1588, 1612),
    (1998, 2003),
    (2123, 2127),
    (2398, 2402),
    (2498, 2502),
    (2808, 2842),
    (3098, 3122),
    (3678, 4002),
]
UNIT = 10**6
S = [(i * (UNIT // 1000), j * (UNIT // 1000)) for i, j in BANDS]


def hulls(vals):
    out = []
    for l, h in sorted(vals):
        if out and l <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], h))
        else:
            out.append((l, h))
    return out


def exclude(L, R, bands, target, tolerance):
    terms = []
    for (a, b), (c, d) in combinations_with_replacement(bands, 2):
        if 2 * R < a + c or 2 * L > b + d:
            continue
        low = max(0, L - b, c - R)
        high = min(R - a, d - L)
        if low <= high:
            terms.append((low**2, high**2))
    if not terms:
        return True
    sums = [(0, 0)]
    for _ in range(15):
        sums = hulls((l + p, h + q) for l, h in sums for p, q in terms)
    lo = max(0, L - 2 * UNIT, 2 * UNIT - R)
    hi = max(abs(L - 2 * UNIT), abs(R - 2 * UNIT))
    return all(h + hi**2 < target - tolerance or l + lo**2 > target + tolerance for l, h in sums)


def visit(L, R, *data):
    if exclude(L, R, *data):
        return 1, R - L
    if L + 1 >= R:
        raise ArithmeticError(L, R)
    M = (L + R) // 2
    n, s = visit(L, M, *data)
    m, t = visit(M, R, *data)
    return n + m, min(s, t)


if __name__ == "__main__":
    print("Bands / 1000", BANDS)
    # Compute an outer cover of all possible values of A on this range.
    cover = []

    def collect(L, R):
        if exclude(L, R, S, 2 * UNIT**2, 6 * UNIT**2 // 1000):
            return
        if R - L <= 31:
            cover.append((L, R))
            return
        M = (L + R) // 2
        collect(L, M)
        collect(M, R)

    collect(0, 3420 * (UNIT // 1000))
    cover = hulls(cover)
    assert cover[0][0] > 2450 * (UNIT // 1000)
    print("Cover for A /", UNIT, cover)
    K = [(2460, 2480), (2600, 2620), (2660, 2680), (2790, 2820), (3110, 3120)]
    U = UNIT // 1000
    assert all(any(a * U <= l <= h <= b * U for a, b in K) for l, h in cover)
    T = [((a - 1) * U, (b + 1) * U) for a, b in K]
    n, w = visit(0, 3100 * (UNIT // 1000), T, UNIT**2, 3 * UNIT**2 // 1000)
    print("Second pass", n, "closed intervals, narrowest width", w, "/", UNIT)
    print("No M in [0,3.1]")
