"""Arithmetic checks for the two exceptional determinant arguments."""

from fractions import Fraction as Q
from itertools import product, combinations
from math import comb

alpha = Q(3, 2)
ratio = Q(127, 32)


def eight():
    before = [
        alpha**5 + 1 + Q(15, 8),
        alpha**5 + Q(1, 2) + Q(3, 4) + Q(6, 4),
        alpha**4 + 1 + Q(15, 4),
    ]
    for v in before:
        assert v**2 < 8 * ratio**2
    assert (Q(8, 9) * alpha**6 + Q(15, 16)) ** 2 < 8 * ratio**2
    assert (2**8 * Q(314, 100) ** 8 / (9 * 40320)) ** 2 > 8
    print("Preliminary bounds at eight", *before)
    # Choose arbitrary affine right sides and check loss on all pairs
    # of subsets. The bit coordinates are the evaluations on the
    # independent witness directions. No assumption on correlations
    # between different lifts.
    pairs = 0
    for a in range(1, 64):
        total = Q(0)
        for b in range(64):
            c = a ^ b
            if b >= c or b & c:
                continue
            assert b | c == a
            pairs += 1
            right1 = (31 * b + 11 * a) & b
            right2 = (13 * c + 7 * a) & c
            hit = sum((v & b == right1 and v & c == right2) for v in range(64))
            assert hit == 2 ** (6 - a.bit_count())
            total += Q(hit, 64)
        assert total == Q(1, 2)
    result = alpha**6 - Q(1, 2) + Q(6, 64)
    assert result**2 < 8 * ratio**2
    print("Translations 63 nonzero, disjoint pairs", pairs, "bound", result)


def e7():
    # Coordinates are doubled. Count each perpendicular root system
    # and test the projected minimal vectors in all orientations.
    R = []
    for i, j in combinations(range(8), 2):
        for a, b in product([2, -2], repeat=2):
            v = [0] * 8
            v[i] = a
            v[j] = b
            R.append(tuple(v))
    R.extend(v for v in product([1, -1], repeat=8) if sum(v) % 4 == 0)

    def dot(u, v):
        q, r = divmod(sum(a * b for a, b in zip(u, v)), 4)
        assert r == 0
        return q

    assert len(set(R)) == 240
    for v in R:
        H = {r for r in R if dot(r, v) == 0}
        assert len(H) == 126
        S = {tuple(2 * a - b for a, b in zip(r, v)) for r in R if dot(r, v) == 1}
        assert len(S) == 56 and all(sum(a * a for a in w) == 24 for w in S)
    print("E8 roots", len(R), "perpendicular", len(H), "short projections", len(S))
    assert Q(2 * 10, 4) == 5 and Q(10, 25) == Q(2, 5)
    assert Q(3, 2) + Q(10, 4) == 4
    assert {a * a % 5 for a in range(1, 5)} == {1, 4}
    n = 2 * 126 * Q(12, 7)
    assert n == 432
    assert (Q(11, 18) - Q(5, 24)) * n + 42 == 216
    # An index-three extension in rank sixteen.
    assert Q(15 * 3, 3**2) == 5
    assert sum(Q(2 * m, 9) for m in [15, 3]) == 4
    assert 15 * 14 + 3 * 2 == 216
    print("Rank 24 roots >=", n, "at least 216 remain, example 216")


def five():
    for ki, kj, li, lj in product(range(13), range(13), range(5), range(5)):
        if li + lj < 4 or 2 * ki + li > 2 * kj + lj:
            continue
        sqx = Q(2) ** (2 * (kj - ki) + lj - li - 2)
        assert (Q(2) ** (ki - 1 - kj - lj)) ** 2 * sqx <= Q(1, 16) ** 2
        assert (Q(2) ** (kj - 1 - ki - li)) ** 2 <= sqx / 16
    a = alpha**5 + Q(1, 4) + Q(15, 16)
    b = Q(2048, 32 + 216) + Q(15, 32)
    assert max(a, b) ** 2 < ratio**2 * 5
    print("Bounds at five", a, b)
    print("Both cases below", ratio / 4, "times Barnes-Wall")


if __name__ == "__main__":
    assert __debug__
    eight()
    e7()
    five()
