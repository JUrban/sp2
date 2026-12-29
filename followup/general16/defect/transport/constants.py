"""Arithmetic for the affine pairing estimate. Standard library only."""

from fractions import Fraction as Q


def ensure(b):
    if not b:
        raise ArithmeticError


def entropy(p):
    # Return ((2^H(1/p))^p) as a rational.
    return Q(p**p, (p - 1) ** (p - 1))


def check():
    m = 512
    budget = Q(1, 2048) * (Q(16, 9) * 768 + Q(4, 3) * 160 + Q(1, 3) * 512)
    print("Sample failure at most", budget)
    ensure(budget < 1)
    scale = Q(251, 1000)
    ensure(Q(m, 4 * (m - 1)) < scale)
    bad_x = Q(1, 2) + Q(10000, 4 * 2048 * m)
    bad_bits = scale * (Q(3072, 4 * 768) + Q(256, 512) + 1)
    print("Good outcome probability at least", (1 - bad_x) * (1 - bad_bits))
    ensure((1 - bad_x) * (1 - bad_bits) > Q(1, 8))
    # Wrap contribution: square of sqrt(u)+sqrt(v), strictly below t.
    u, v, t = Q(1, 3072), Q(1, 320 * m), Q(3, 16) ** 2 / 80
    ensure(t > u + v and (t - u - v) ** 2 > 4 * u * v)
    ensure(Q(1, 32) + Q(1, m) + Q(1, 192) + Q(1, 80) < Q(1, 18))
    ensure(Q(16, 80) < Q(1, 4))
    # H(1/80)+H(1/18)<.42
    ensure(entropy(80) ** 45 * entropy(18) ** 200 < 2**1512)
    ensure(4096 * (m + 1) < 2 ** (2 * m // 25))
    ensure(Q(m + 2, m + 1) ** 25 < 4)
    ensure(1 - 20 * (Q(1, 32) + Q(2, 100) + Q(2, 16)) ** 2 > Q(1, 4))
    # Volume and Gaussian constants. pi^2<10, e<3.
    ensure(16**2 * 9 * 2 * Q(22, 7) * 3 < 256**2)
    ensure(256 * (23 + 16) < 2**14 and 14 * 16 + 20 < m // 2)
    ensure(2048 * m == 1024**2)
    print("PASS")


if __name__ == "__main__":
    check()
