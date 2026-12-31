"""Compare the exterior projection dimensions and the stability margins."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import floor


def prices():
    # r=5, at five groups the first five prices must sum to more than four.
    top = 0
    for g in range(1, 7):
        for row in combinations_with_replacement([Q(1, 2), 1, 2, 4, 8], g):
            if g >= 5 and sum(row[:5]) <= 4:
                continue
            val = Q(1, 8) / row[0] + sum(Q(1, 4) / x for x in row)
            top = max(val, top)
    assert top == Q(19, 8)
    print("rank ten price bound", top)


def flat(b, d):
    return Q(1, 2) + Q(2) ** (b - d - 1)


def dims():
    eps = Q(1, 10)
    assert Q(3, 32) + Q(1, 256) < eps
    assert Q(3, 128) + Q(1, 256) < Q(1, 32)
    assert 16 - 6 / Q(23, 2) > Q(17, 2)
    assert 16 - eps > Q(127, 8)
    assert 16 - eps - Q(13, 4) > 12
    assert 16 - eps - Q(1, 4) / 7 > Q(157, 10)
    for r in range(1, 6):
        rej = Q(3, 4) + Q(r, 2) if r < 5 else Q(19, 8)
        assert (16 - eps - rej) / 4 > rej + 3 * eps
        l1 = 16 - 5 * min(rej, Q(r, 2)) - 13 * eps
        l2 = 16 - eps - rej - Q(8, 3) * (rej + 3 * eps)
        bound = flat(6 - 2 * r, 0)
        bound2 = flat(6 - 2 * r + 1, 0)
        assert l1 > bound
        if r >= 2:
            assert l2 > bound2
        if r == 1:
            assert l2 > 0
            assert Q(1, 2) / (16 - eps - rej - 8) < Q(1, 10)
            assert 16 - eps - Q(3, 5) >= Q(153, 10)
            assert 10 * Q(153, 10) - 128 > 16
            assert Q(1549, 256) + 8 + Q(1, 3) + Q(1, 10) < 16 - eps
        print("r", r, "universal", l1, bound, "no regular", l2, bound2)


def grid():
    eps = Q(1, 32)
    # Adjust the grid argument from epsilon below 1/64.
    R = Q(11, 4)
    A = 16 - eps - R
    assert A / 4 > R + 3 * eps
    assert Q(1, 2) / (A - 8) < Q(1, 10)
    R = Q(21, 10)
    A = 16 - eps - R
    assert Q(3, 8) * (10 * A - 128) > R + 3 * eps
    assert Q(1549, 256) + 8 + Q(4, 3) + Q(1, 10) < 16 - eps
    assert 10 * eps + 5 * 2 < Q(32, 3)
    for b, minw, rmax in [
        (4, 8, 2),
        (5, Q(32, 3), Q(3, 2)),
        (6, Q(64, 5), Q(3, 4)),
        (7, Q(128, 9), Q(1, 4)),
    ]:
        w = 16 - Q(23, 7) * rmax - Q(55, 7) * eps
        assert w > minw
        if b in [6, 7]:
            assert 16 - eps - (8 - b) > minw
        print("b", b, "universal", w, minw)
    assert 16 - 4 * eps > Q(157, 10)


def gap():
    # At even order 2s the small-factor case with s<=5 still vanishes.
    assert (Q(367, 25) * Q(2, 3)) ** 2 / 6000 < Q(2, 100)
    assert 3 * (Q(1, 2) - Q(1, 6) - Q(1, 16)) > Q(3, 5)
    assert all(floor(Q(16, 25) * s) * 9 >= 5 * s for s in (7, 9, 11))
    assert Q(16, 25) - Q(1, 13) >= Q(5, 9)
    print("even order checks passed")


if __name__ == "__main__":
    prices()
    dims()
    grid()
    gap()
