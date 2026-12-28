"""Short arithmetic checks for the layer argument. Standard Python."""

from fractions import Fraction as Q
from math import comb
from itertools import product


def lag(j):
    # j! times Laguerre of parameter 1/2, in ascending order
    a = []
    for i in range(j + 1):
        p = Q((-1) ** i * comb(j, i))
        for k in range(i + 1, j + 1):
            p *= Q(2 * k + 1, 2)
        a.append(p)
    return a


def hat(q):
    p = [0] * len(q)
    for j, c in enumerate(q):
        for i, v in enumerate(lag(j)):
            p[i] += c * v / (4**j)
    return p


def check():
    H = hat([1, Q(3, 2), Q(5, 2)])
    F = hat([1, Q(1, 2), Q(1), -Q(5, 2)])
    assert [128 * x for x in H] == [275, -148, 20]
    assert [1024 * x for x in F] == [931, 602, -356, 40]
    assert 148**2 < 4 * 20 * 275
    d, c, b, a = [1024 * x for x in F]
    disc = 18 * a * b * c * d - 4 * b**3 * d + b * b * c * c - 4 * a * c**3 - 27 * a * a * d * d
    assert disc < 0
    print("Cubic discriminant", disc)
    assert Q(256 * 931, 1024) ** 2 * (Q(3141, 4000) ** 3) * Q(17, 56) ** 5 > Q(822, 100) ** 2
    print("Bound above 8.22 checked")
    # w(2/5)=(5+sqrt(5))/32, larger than 7*(2/5)^2/5.
    assert (Q(32 * 7 * 4, 5 * 25) - 5) ** 2 < 5
    for m in [Q(2, 5), Q(1, 2)]:
        for t in (0, Q(1, 4), 1):
            assert (2 - 2 * m) * (1 + 2 * m - t) + max(Q(0), (1 - 4 * t) * Q(1, 3)) >= Q(7, 3) * (
                1 - t
            )
    for n, g in enumerate([None, 1, Q(4, 3), 2, 4, 8, Q(64, 3), 64, 256]):
        if not n:
            continue
        sq = Q(n, 8) ** n / g
        assert sq >= Q(1, 256) and (sq == Q(1, 256)) == (n == 8)
        print("Projected dimension", n, "squared covolume lower bound", sq)
    # This enumeration is optional. It counts E8 minimum vectors directly.
    integral = 4 * comb(8, 2)
    halves = sum(sum(c) % 2 == 0 for c in product(range(2), repeat=8))
    assert integral + halves == 240 and (integral + halves) // 2 == 15 * 8
    print("All checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
