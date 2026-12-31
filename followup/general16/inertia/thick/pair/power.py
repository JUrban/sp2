"""Power-weight benchmarks for the exact positive pair of density 0.09484."""

from counts import *


def bands(A, q):
    for p in (0, 3, 4, 5):
        widths = range(2, 21, 2) if p == 0 else range(10, 21)
        print("power", p)
        for k in widths:
            h = Q(k, 10)
            value = count(A, q, h, p)
            assert value.rad() < arb("0.00101")
            print("%4s" % str(h), value.str(12))


if __name__ == "__main__":
    assert __debug__
    A, B = read()
    assert sum(w for x, w in A if x == 1) == 6800
    _, V = finite(A, B)
    ctx.prec = 640
    q = list(coefficients(B, V))
    bands(A, q)
