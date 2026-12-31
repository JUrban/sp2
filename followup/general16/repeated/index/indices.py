"""Exact rounding up of the two capacities and comparison with D/256."""

from fractions import Fraction as Q
from math import isqrt

grid = 10**12


def sqrtlo(n):
    v = isqrt(n * grid**2)
    assert v * v <= n * grid**2 < (v + 1) ** 2
    return Q(v, grid)


def check(k, r, d):
    # A violation must have p>sqrt(d)/16. We test the polynomial
    # at a positive lower bound. If its value is nonnegative,
    # this point is at least the positive root.
    h = sqrtlo(2**k)
    p = sqrtlo(d) / 16
    a = Q(1, 2) + 2 / h
    rhs = p * (p - a)
    b = k - r
    w = sqrtlo(2**b)
    if r == 0:
        return rhs >= (k + 4) / (2 * h)
    z = (1 + Q(1, 2 ** (r // 2))) / 2
    u = min(Q(1, 4), 1 / w)
    c = z * (z - Q(1, 2))
    t = c + (Q(1, 2) - c) * u
    if b >= 8:
        t = min(t, (z - Q(1, 2)) * (b + 4) / w + (1 - z) * u)
    return rhs >= t


def main():
    print("k, index divisor, first index above 128, caps by even rank (divisibility only)")
    for k in range(8, 17):
        step = 2 ** (16 - k)
        first = (128 // step + 1) * step
        limits = []
        for r in range(0, k + 1, 2):
            possible = [d for d in range(step, 325, step) if not check(k, r, d)]
            top = max([0] + possible)
            assert top <= 128 and check(k, r, first)
            limits.append(top)
        print(k, step, first, limits)
    # For 0 <= k < 8, p>sqrt(D)/16 implies p>16/h.
    assert 2**7 < 14**2
    # Odd K or the two small planes give p<=1/2+2/h.
    assert Q(1, 2) + Q(2, 16) < sqrtlo(128) / 16
    print("All remaining indices <= 128")


if __name__ == "__main__":
    main()
