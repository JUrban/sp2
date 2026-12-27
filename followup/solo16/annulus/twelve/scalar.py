"""Fixed point helpers for the standard-library arithmetic check.

An integer a in this file represents a / 2**192. Bounds are outward.
"""

from fractions import Fraction as F
from math import isqrt, comb

bits = 192
B = 1 << bits


def up(a, b):
    return -((-a) // b)


def downscaled(x):
    return B * x.numerator // x.denominator


def upscale(x):
    return up(B * x.numerator, x.denominator)


def mullo(a, b):
    return (a * b) >> bits


def mulhi(a, b):
    return -((-a * b) >> bits)


def root(a):
    return isqrt(a << bits)


def absmul(x, y):
    # product of an arbitrary interval x by a nonnegative one y
    assert y[0] >= 0
    return (mullo(x[0], y[0] if x[0] >= 0 else y[1]), mulhi(x[1], y[1] if x[1] >= 0 else y[0]))


def power(x, n):
    assert x[0] >= 0
    return (x[0] ** n >> ((n - 1) * bits), -((-(x[1] ** n)) >> ((n - 1) * bits)))


def invpos(x):
    assert x[0] > 0
    return (B**2 // x[1], up(B**2, x[0]))


def interval(x):
    return downscaled(x), upscale(x)


def expminus(lo, hi):
    # For 0<=v<=1 we have 1-v <= exp(-v) <= 1/(1+v)
    assert 0 <= lo <= hi < B << 80
    a = B - up(hi, 1 << 80)
    b = up(B**2, B + (lo >> 80))
    for j in range(80):
        a = (a * a) >> bits
        b = -((-b * b) >> bits)
    return a, b


def arct(k, n):
    return sum(F((-1) ** j, (2 * j + 1) * k ** (2 * j + 1)) for j in range(n))


pi = downscaled(16 * arct(5, 48) - 4 * arct(239, 15)), upscale(16 * arct(5, 49) - 4 * arct(239, 14))
assert pi[1] - pi[0] <= 2


def H(x):
    assert x > 0
    r = root(downscaled(x))
    R = root(upscale(x)) + 1
    e = expminus(136 * r // 25, up(136 * R, 25))
    return (
        2500000 * e[0] * B**8 // (R**7 * (root(R) + 1)),
        up(2500000 * e[1] * B**8, r**7 * root(r)),
    )


def gegen(n):
    v = [0] * (n + 1)
    for k in range(n // 2 + 1):
        m = n - 2 * k
        v[m] = F((-1) ** k * comb(6 + n - k, n - k) * comb(n - k, k) * 2**m, comb(n + 13, n))
    assert sum(v) == 1
    return v
