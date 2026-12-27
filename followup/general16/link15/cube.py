"""Projected line construction and exact trade for ten six-element supports."""

from collections import Counter
from itertools import product, combinations


def blocks():
    # Coordinates are nonzero elements of F_2^4, written as binary integers.
    family = []
    for z in range(16):
        S = []
        for x in range(16):
            p = z ^ x
            if (p & 3 == 3) != (p >> 2 == 3):
                S.append(x)
        if 0 not in S:
            family.append(S)
    assert len(family) == 10 and all(len(s) == 6 for s in family)
    assert all(len(set(s) & set(t)) == 2 for s, t in combinations(family, 2))
    print("Blocks", family)
    return family


def contact_check(family, full):
    # Coordinates printed in units with the last 15 scaled by 1/sqrt(2).
    points = []
    for i, S in enumerate(family):
        for signs in product([-1, 1], repeat=6):
            levels = (0, 2, 4, 6) if i < full else (0, 2, 5)
            if signs.count(-1) in levels:
                u = [0] * 15
                for j, q in zip(S, signs):
                    u[j - 1] = q
                points.append(tuple(u))
    assert all(sum(x * x for x in u) == 6 for u in points)
    hist = Counter(sum(x * y for x, y in zip(u, v)) for u, v in combinations(points, 2))
    assert set(hist) <= {-6, -4, -2, 0, 2}
    assert hist[-6] == 16 * full
    lines = {min(u, tuple(-x for x in u)) for u in points}
    m = len(points)
    ell = len(lines)
    assert (m, ell) == (220 + 10 * full, 220 - 6 * full)
    assert 3 * m + 5 * ell == 1760
    print(full, m, ell, dict(sorted(hist.items())))


def downsets():
    low = [32] * 17
    count = 0

    def visit(D, first):
        nonlocal count
        count += 1
        k = len(D)
        B = D | {x ^ (1 << i) for x in D for i in range(5)}
        low[k] = min(low[k], len(B))
        if k < 16:
            for x in range(first, 32):
                if all((x ^ (1 << i)) in D for i in range(5) if x >> i & 1):
                    visit(D | {x}, x + 1)

    visit(set(), 0)
    print("Downsets", count, "minimum sizes", low)
    for k, n in enumerate(low):
        m = 32 + k - n
        ell = min(22, 16 + k, m)
        assert 3 * m + 5 * ell <= 176


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    family = blocks()
    for full in range(11):
        contact_check(family, full)
    downsets()
