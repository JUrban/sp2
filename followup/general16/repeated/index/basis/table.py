"""Fractions in the affine basis test. Python 3 standard library."""

from fractions import Fraction as F
from math import comb


def cost(t, n, d):
    r = 2 ** (n - 1)
    return F(r ** (16 - d), 2 ** (8 * n)) * sum(
        comb(d - t, j - t) * r**t * (r - 1) ** (j - t) * F(1, 2**j) * (F(1, 2**j) - F(1, 32))
        for j in range(t, 5)
    )


def compare(d, n, odd):
    v = [cost(t, n, d) for t in range(5)]
    assert all(v[i] > v[i + 1] for i in range(4))
    a = 2 ** (16 - d)
    b = a * (d + 1)
    total = (1 + odd) * (a * v[0] + b * v[1] + (288 - a - b) * v[2])
    if odd and d == 16:
        total = 2 * (2 * v[1] + 286 * v[2])
    c = F(5, 128)
    q = F(53, 1000) if d == 16 and not odd else F(3, 50)
    print(
        "rank",
        d,
        "depth",
        n,
        ["even", "odd"][odd],
        "error",
        total,
        "test",
        q,
        "slack",
        q * (q - c) - total,
    )
    assert total < q * (q - c)
    # A shift n -> n+1 multiplies each nonconstant numerator factor r-1
    # by 2+1/(r-1), decreasing in n. The other factors grow by two.
    assert 2 ** (16 - d) * (2 + F(1, 2 ** (n - 1) - 1)) ** 4 < 256
    assert all(cost(t, n + 1, d) < cost(t, n, d) for t in range(5))


if __name__ == "__main__":
    for d, starts in [(16, (3, 3)), (15, (4, 4)), (14, (5, 6)), (13, (9, 10))]:
        for odd, n in enumerate(starts):
            compare(d, n, odd)
