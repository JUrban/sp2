"""Independent check of determinant comparisons using integral interval bounds."""

from collections import Counter
from fractions import Fraction as Q
from math import isqrt


def lower_sqrt(n):
    v = 1 << 60
    return Q(isqrt(n * v * v), v)


def check():
    # In the original phase units the norm bound is one,
    # the density goal is (4095/4096) * 16 * sqrt(n).
    status = Counter()
    for D in range(1, 400):
        g = 0
        while not D % (4 ** (g + 1)):
            g += 1
        a = 2**g
        n = D // (a * a)
        T = Q(4095, 256) * lower_sqrt(n)
        assert T > 15
        for h in (0, 1, 2):
            d = D * 3**h
            if d >= 400 or d % 4 not in [0, 1]:
                continue
            if D == 1 or (D == a * a and h == 0):
                status["grid"] += 1
                continue
            m = 1
            while m * m * d < 256:
                m += 1
            c = 256 / (a * lower_sqrt(3**h))
            # Other than a prime-3 character with a nontrivial kernel, an
            # exterior character sees every site. Index three suffices.
            m1 = 1
            while m1 * m1 * 9 * d < 256:
                m1 += 1
            U = c / m
            Z = c / (3 * m1)
            L = T - Q(11, 4)
            assert L > 0
            if L > U:
                status["capacity"] += 1
            elif L > Z and T > U + Q(4, 3) * U / (L - Z) ** 2:
                status["second moment"] += 1
            else:
                k = {8: 7, 12: 6, 29: 4, 32: 4, 36: 4}[d]
                assert L > c / k
                status["root count"] += 1
    print(sorted(status.items()))
    assert status == {"grid": 6, "capacity": 260, "second moment": 15, "root count": 6}


if __name__ == "__main__":
    check()
