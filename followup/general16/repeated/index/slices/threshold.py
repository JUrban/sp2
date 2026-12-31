"""Exact sufficient conditions for the two-adic slice bound.

The first row uses the extra test at an affine dependence. Lower
thresholds in the other rows use just the two restricted indices.
Standard library only. Denominators in atom() encode upper bounds.
"""

from fractions import Fraction as F
from math import comb


def invsqrt(e):
    # sqrt(2)<99/70
    return F(1, 2 ** ((e + 1) // 2)) * (F(99, 70) if e % 2 else 1)


def atom(k, total, m, dep):
    s0 = 16 - 2 * k
    n = (total + s0 - 1) // s0
    s = 16 - 2 * m
    r = 16 - m
    gap = n * s0 - total

    def terms(t):
        first = invsqrt(2 * r + (n - 2) * (s + t) - gap)
        second = invsqrt(14 + (n - 1) * (s + t) - gap)
        return first + second

    if k == 5:
        assert n == 4
        # Core upper bound per group before the fraction 2^(-j).
        basic = invsqrt(4 * s - gap)
        if dep:
            return basic * F(5, 4) / 2**m
        return basic * min(F(3), 1 + F(4, 2**m))
    if dep:
        return max(2**t * terms(t) for t in range(m))
    return 2**m * terms(0)


def test(k, total, threshold, d):
    assert 3 <= k <= 5
    error = F(0)
    for dep in [0, 1]:
        costs = [
            comb(17, m) * atom(k, total, m, dep) * F(1, 2**j) * (F(1, 2**j) - F(1, 2**k))
            for j in range(k)
            for m in [j + dep]
        ]
        print("  dependent" if dep else "  independent", sum(costs))
        error += sum(costs)
    q = F(threshold, 10000)
    margin = q * (q - F(1, 128) - F(1, 2**k)) - error
    print(16 - 2 * k, total, "error", error, "upper", q, "D", d, "slack", margin)
    assert margin > 0
    assert (16 * q) ** 2 < d


if __name__ == "__main__":
    for row in [
        (5, 19, 624, 1),
        (5, 20, 571, 1),
        (5, 22, 500, 1),
        (5, 24, 450, 1),
        (4, 23, 1050, 3),
        (4, 21, 1270, 5),
        (4, 19, 1600, 7),
        (3, 22, 1760, 9),
        (3, 21, 1900, 11),
        (3, 20, 2610, 19),
    ]:
        test(*row)
