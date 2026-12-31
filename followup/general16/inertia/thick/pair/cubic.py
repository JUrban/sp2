"""Additional counts for the cubic corrections. Same exact pair as counts.py."""

from counts import *

if __name__ == "__main__":
    assert __debug__
    A, B = read()
    assert sum(w for x, w in A if x == 1) == 6800
    _, V = finite(A, B)
    ctx.prec = 640
    q = list(coefficients(B, V))
    for h, lo in [(Q(1, 8), 7023), (Q(3, 20), 7031), (Q(1, 5), 7043)]:
        m = [count(A, q, h, p) for p in (1, 2, 3)]
        v = (90 * m[0] - 26 * m[1] - m[2]) / 63
        assert lo < v < lo + 2
        print(h, v.str(10))
