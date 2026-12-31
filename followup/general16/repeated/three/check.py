"""Arithmetic of the ternary-grid argument, including individual root characters."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb


def roots(n):
    rows = []
    for i, j in combinations(range(n), 2):
        for a, b in product([2, -2], repeat=2):
            v = [0] * n
            v[i], v[j] = a, b
            rows.append(tuple(v))
    if n == 8:
        rows.extend(v for v in product([1, -1], repeat=8) if sum(v) % 4 == 0)
    return rows


def characters():
    row = roots(8)
    assert len(row) == 240
    counts = Counter()
    for v in product((-1, 0, 1), repeat=8):
        d = sum(x * x for x in v)
        h = sum(sum(a * b for a, b in zip(u, v)) % 3 != 0 for u in row)
        parity = int(d == 8 and v.count(-1) % 2)
        assert h == [0, 156, 114, 162, 156, 168, 162, 156, 114, 168][d + parity]
        counts[d % 3, h] += 1
    hist = Counter()
    for (a, i), m in counts.items():
        for (b, j), n in counts.items():
            if (a + b) % 3 == 0 and i + j:
                if i + j == 324:
                    assert 240 - i in (72, 78) or 240 - j in (72, 78)
                hist[i + j] += m * n
    print("Product characters", sorted(hist.items()))

    hist2 = Counter()
    row = roots(16)
    assert len(row) == 480
    for d in range(3, 17, 3):
        h = sum(sum(u[:d]) % 3 != 0 for u in row)
        assert h != 324 or d >= 9
        hist2[h] += comb(16, d) * 2**d
    print("Checkerboard characters", sorted(hist2.items()))
    for r in (hist, hist2):
        assert set(r) == {162, 270, 324}
        assert sum(r.values()) == (3**7 + 1) * (3**8 - 1)


def types():
    candidates = []
    types = [("A" + str(k), k, k * (k + 1)) for k in range(1, 9)]
    types.extend(("D" + str(k), k, 2 * k * (k - 1)) for k in range(4, 9))
    types.extend([("E6", 6, 72), ("E7", 7, 126), ("E8", 8, 240)])

    def go(t, n, rows, labels):
        if rows in (72, 78):
            assert "A8" in labels or "E6" in labels
            candidates.append((rows, labels))
        for i in range(t, len(types)):
            label, a, b = types[i]
            if n + a <= 8 and rows + b <= 78:
                go(i, n + a, rows + b, labels + (label,))

    go(0, 0, 0, ())
    print("Possible zero-layer constituents", sorted(candidates))

    e6 = [v for v in roots(8) if v[-1] == v[-2] == v[-3]]
    assert len(e6) == 72
    # Lines, since at most one sign of an orthogonal basis element matters.
    lines = [x for x in e6 if next(t for t in x if t) > 0]

    def orthogonal(A):
        return max(
            [0]
            + [
                1 + orthogonal([y for y in A[i + 1 :] if sum(a * b for a, b in zip(x, y)) == 0])
                for i, x in enumerate(A)
            ]
        )

    assert orthogonal(lines) == 4
    assert Q(10, 82) < Q(1, 8)


def arithmetic():
    # w mod 6, incompatibility and reflection through the zero layer
    for allowed in ((0, 3, 1, 2), (0, 3, 4, 5)):
        for t in allowed:
            if t % 3:
                assert -t % 6 not in allowed
    f0, f1 = Q(1326, 100), Q(141, 10)
    q = 16 - Q(1, 256)
    assert (q - f0 - 1) ** 2 > 3 and q - f0 > 1
    for p in (Q(162, 512), Q(270, 512)):
        assert 1 - 5 * p / 3 > 0
        assert (1 - p) * 6 + 2 * p / 3 * (f0 - 6) > Q(16, 3)
    p = Q(324, 512)
    assert 1 - 5 * p / 3 < 0
    c = Q(32, 3)
    assert (1 - p) * c + 2 * p / 3 * (f1 - c) > Q(16, 3)
    assert 2 * q + 4 * c - 6 * f0 < 0
    gaps = [(q - f) * (f - c) ** 2 - 4 * f / 3 for f in (f0, f1)]
    assert gaps[0] > Q(7, 10) and gaps[1] > 3
    assert f1 - 6 > 8
    assert 4 * Q(16, 3) / 64 == Q(1, 3)
    assert Q(162, 512) * 8 / 6 - Q(1, 3) > Q(1, 256)
    print("Cubic margins", *gaps)


if __name__ == "__main__":
    arithmetic()
    types()
    characters()
