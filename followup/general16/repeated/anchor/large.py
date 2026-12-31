"""Integer comparison and binary stability using only rational numbers."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement as cwr
from math import isqrt, ceil
from functools import lru_cache

U = Q(159, 10)
eps = 16 - U


@lru_cache(None)
def bound(a, k, special):
    # Return the maximum before division by sqrt(n), plus a witness.
    best = None
    for t in range(9):

        def B(j):
            if t < j:
                return 0
            return Q(256, a * 2**j) * min(
                Q(3, 4) ** (t - j), Q(1, ceil(Q(k, 2**j)) + int(j == 0 and special))
            )

        if t == 0 and a == 1:
            val = (B(0), 0, 0, 0)
            best = max(val, best or val)
            continue
        for u, v in cwr((Q(1, 2), 1, 2, 4), 2):
            R = Q(3 + (a > 1), 8) / u + Q(t, 4) / v
            A = B(0)
            if u < 4:
                A = min(A, max(4 * u, B(1) + 2 * u))
            if v < 4:
                A = min(A, max(4 * v, B(2) + 2 * (u + v)))
            val = (A + R, t, u, v)
            best = max(val, best or val)
    return best


def determinant(n, g, improve=False):
    a = 1 << g
    D = n * a * a
    if D % 4 not in (0, 1):
        return (0, 0, 0, 0)
    k = 1 + isqrt(255 // D)
    better = D in (8, 17, 65) or (improve and 29 <= D <= 40)
    return bound(a, k, better)


def integers():
    assert 8 + Q(19, 4) < U
    assert (256 + Q(19, 4)) ** 2 < 269 * U**2
    best = []
    for n in range(2, 269):
        if not n % 4:
            continue
        for g in range(5):
            c, t, u, v = determinant(n, g)
            if c * c >= U**2 * n:
                assert (n, g, c, t) == (257, 0, 256, 0)
                # With g=0, t>=1 gives at most 192+19/4.
                assert (192 + Q(19, 4)) ** 2 < U**2 * n
                print("possible large", n, g, c, t, u, v)
            else:
                best.append((c * c / n, n, g, c, t, u, v))
    sq, n, g, c, t, u, v = max(best)
    print("next", n, g, c, t, u, v, "mass squared", sq)


def prices():
    half = Q(1, 2)
    assert U > Q(127, 8)
    assert U - Q(13, 4) > 12
    vals = []
    univ = []
    for g in range(1, 7):
        for row in cwr([half, 1, 2, 4, 8], g):
            if g >= 5 and sum(row[:5]) <= 4:
                continue
            r = sum(Q(1, 4) / v for v in row)
            vals.append(r + Q(1, 8) / row[0])
            if g <= 5:
                univ.append(r)
                if row.count(half) < 4:
                    assert r <= Q(15, 8)
    R = max(vals)
    assert R == Q(19, 8) and max(univ) == Q(33, 16)
    assert (U - Q(11, 4)) / 4 > Q(11, 4) + 3 * eps
    assert Q(1, 2) / (U - Q(11, 4) - 8) < Q(1, 10)
    for D in (R, Q(21, 10)):
        assert Q(3, 8) * (10 * (U - D) - 128) > D + 3 * eps
    assert U - R - 2 * (R + 3 * eps) > 8
    assert Q(1549, 256) + 8 + Q(4, 3) + Q(1, 10) < U
    assert 10 * eps + 5 * Q(15, 8) < Q(32, 3)
    assert 2 * (U - Q(33, 16)) - Q(64, 3) > 6
    print("rank ten price caps", R, max(univ))


def universal():
    for b, D, w in (
        (3, Q(33, 16), 8),
        (4, 2, 8),
        (5, Q(5, 4), Q(32, 3)),
        (6, Q(5, 8), Q(64, 5)),
        (7, Q(1, 4), Q(128, 9)),
    ):
        val = 16 - Q(23, 7) * D - Q(55, 7) * eps
        assert val > w
        print("universal b", b, "at", D, "gives", val, ">", w)
    assert U - 3 > Q(32, 3) and U - Q(5, 2) > Q(64, 5) and U - 1 > Q(128, 9)
    assert U - 3 * eps == Q(78, 5)


if __name__ == "__main__":
    integers()
    prices()
    universal()
