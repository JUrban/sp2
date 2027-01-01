"""Rational comparisons for the large even part and the coordinate test."""

from fractions import Fraction as Q
import sys

if not __debug__:
    sys.exit("Run with assertions enabled")


def finish():
    # r bounds the affine rank of the exceptional binary tests.
    m = Q("31.96")
    c = Q("25.6")
    f = Q("5.5")
    a = Q("27.96")
    assert a / (3 * (a - c)) + Q(3, 2) < f
    assert (m - 3) / 8 + Q(3, 2) < f
    print("l u r energy upper, final square upper and available mass product")
    for x, y, r, u, v in [
        ("27.96", "28", 7, 67, 104),
        ("28", "28.5", 4, 58, 93),
        ("28.5", "28.8", 4, 54, 88),
        ("28.8", "28.96", 4, 53, 86.5),
    ]:
        l, b = Q(x), Q(y)
        t = f * (256 / l - 1) + 4 * r / (l - c) * (2 * c / l - 1) ** 2 * (b / 4 + l / (l - 4) - f)
        assert t < u
        assert Q(v) - u - 4 > 0 and (Q(v) - u - 4) ** 2 > 16 * u
        assert Q(v) < b * (m - b)
        print(l, b, r, u, Q(v), b * (m - b))
    assert 14 + 2 * (a - 2 - 14) > 28
    assert Q("15.9979") - Q(1, 4) / Q("15.902") > Q("15.982")
    assert Q("31.96") * Q(".50001") < Q("15.982")


def improved():
    # Upper bound on log z by the odd alternating partial sum.
    def I(x, y):
        z = max(1, min(2 * x / (2 - y), Q(3, 2)))
        L = sum((-1) ** (j + 1) * (z - 1) ** j / Q(j) for j in range(1, 16))
        return 2 * x * L - (2 - y) * (z - 1)

    tot = Q("1.55")
    slack = 1
    for i in range(9):
        a, b = (
            (Q(78 + 6 * i, 100), Q(72 - 6 * i, 100))
            if i < 4
            else (Q(1), Q(4875 - 650 * (i - 4), 10000))
        )
        for j in range(2):
            p = Q(31 + i + j, 40)
            gap = 2 * (a + b) - 1 - (a + I(b, a)) / p - (b + I(a, b)) / (tot - p)
            assert gap > Q(3, 1000)
            slack = min(slack, gap)
    print("Coordinate surplus at 18 endpoints exceeds", Q(3, 1000))
    assert Q(2 * (16 + 4), 65536) < Q(3, 1000)


if __name__ == "__main__":
    finish()
    improved()
