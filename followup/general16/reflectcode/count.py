"""Exact upper bounds on the number of excess charges in collision.md."""

from fractions import Fraction as Q
import sys


def count(q, B):
    # All lengths in the squared norm divided by 4
    h = 2 * q - 1
    L = 3 - q
    assert 0 < h and q < Q(2, 3) and L < B < 4
    a = (h / (2 * q)) ** 2
    assert a < Q(1, 16)
    maxlines = (1 - a) // (Q(1, 16) - a)

    def signed(n):
        D = (n + n * (1 - Q(n, 16)) / (a * (n - 1))) / 2
        assert D >= 0
        triples = (10 * Q(n, 5) ** 3) // 1
        extra = (6 * Q(n - 1, 4) ** 2 * D) // 1
        return triples + 3 * min(triples, extra)

    nt, m = max((signed(n), n) for n in range(3, maxlines + 1))
    v = (B - L) ** 2 / (B * (1 - q))
    w = ((B - 2) / B) ** 2
    assert v < 1 and (1 - v) ** 2 / 13 > w
    nb = (1 - w) // ((1 - v) ** 2 / 13 - w)
    return maxlines, m, nt, nb, nt * nb


if __name__ == "__main__":
    print("q B maxlines maximizing_n signed_triples long_per_triple total")
    if len(sys.argv) > 1:
        tests = [tuple(map(Q, sys.argv[1:]))]
    else:
        tests = [(Q(i, 200), Q(j, 100)) for j in (246, 248, 250, 252) for i in range(122, 130)]
    for q, B in tests:
        print(q, B, *count(q, B))
