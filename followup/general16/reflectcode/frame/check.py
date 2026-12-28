"""Independent finite arithmetic for the order bounds. Only standard Python."""

from fractions import Fraction as Q
from math import factorial
from itertools import combinations


def mean(q):
    return sum(Q(min(j, q - j), q) ** 2 for j in range(q)) / q


def check():
    assert sum(Q(30, 19) ** j / factorial(j) for j in range(6)) > Q(19, 4)
    for q in range(1, 51, 2):
        assert mean(q) == (1 - Q(1, q * q)) / 12
    assert (Q(3, 2) - Q(9, 10)) ** 2 < Q(3, 2) / 4
    for p in (3, 5, 7):
        good = []
        if p == 7:
            # At least one coordinate must have maximum absolute residue 3.
            assert 16 * Q(2, 7) ** 2 < Q(3, 2)
        if p == 5:
            assert 16 * Q(1, 5) ** 2 < Q(3, 2)
        for t in range(1, 17):
            if t * Q(p // 2, p) ** 2 >= Q(9, 10) + Q(p - 1, p):
                good.append(t)
        if p == 3:
            assert good == [15, 16]
        else:
            assert 16 * Q(p + 1, 12 * p) < Q(9, 10) + Q(p - 1, p)
    mixed = []
    for a in range(8, 17):
        for b in (15, 16):
            for c in range(a + b - 16, min(a, b) + 1):
                mixed.append(Q(a - c, 4) + Q(b - c, 9) + Q(c, 36))
    print("Mixed order maximum", max(mixed))
    assert max(mixed) < Q(3, 2)

    possibilities = []
    for s in range(8, 17):
        for t in range(17 - s):
            d = Q(s, 16) + Q(t, 4)
            if d < Q(3, 2) or d + 1 - 2 * (Q(1, 2) if t else Q(1, 4)) < Q(19, 10):
                continue
            assert s <= 11 and 16 - s - t <= 2
            # Any second independent binary word would have projection
            # distance at least ceil((16-s)/2) and at most twice the zero count.
            if 2 * (16 - s - t) >= (17 - s) // 2:
                assert (s, t) == (8, 6)
            avg = Q(5 * s, 64) + Q(t, 16) + Q(16 - s - t, 4)
            assert avg <= Q(3, 2)
            possibilities.append((s, t, avg))
    print("Quarter coordinates, halves, order-eight mean bound", possibilities)

    # Four distinct sets of zeros outside the fixed support would
    # cover the eight positions. A fully supported code of dimension
    # three cannot have all seven of its nonzero words of weight eight.
    assert 4 * 2 == 8 and 7 * 8 < 16 * 4

    # The binary code of the equality case.
    C = {
        tuple((int.bit_count(j & s) + b) % 2 for j in range(16))
        for s in range(16)
        for b in range(2)
    }
    assert len(C) == 32 and sorted(sum(c) for c in C) == [0] + [8] * 30 + [16]
    assert all(sum(a * b for a, b in zip(c, d)) % 2 == 0 for c, d in combinations(C, 2))
    print("Affine code words", len(C), "minimum nonzero weight", min(sum(c) for c in C if any(c)))
    assert 1 + 16 * Q(1, 304) == Q(20, 19)
    print("All checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
