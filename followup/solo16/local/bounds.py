"""Exact numerical margins for the short-range propagation theorem."""

from fractions import Fraction as Q
from math import factorial as fac, isqrt

p = Q("3.14159")


def need(statement):
    if not statement:
        raise ArithmeticError("failed comparison")


def lower_sqrt(x):
    return Q(isqrt(int(10**18 * x)), 10**9)


def expneg(x):
    need(x > 0)
    # e^(-x) <= (sum (x/64)^i/i!)^(-64)
    return sum((x / 64) ** i / fac(i) for i in range(24)) ** -64


def arctan(n, count):
    return sum(Q((-1) ** i, (2 * i + 1) * n ** (2 * i + 1)) for i in range(count))


def kernel_constants():
    need(p < 16 * arctan(5, 6) - 4 * arctan(239, 3))
    need(16 * arctan(5, 7) - 4 * arctan(239, 2) < Q("3.142"))
    a, b = Q(".044"), Q(".456")
    need(expneg(p) < a and expneg(p / 4) < b)
    need(1 + 2 * a**4 / (1 - a**4) < Q("1.00001"))
    need(2 * a / (1 - a**8) < Q(".089"))
    need(1 - 6 * Q("1.00001") ** 2 * Q(".089") ** 2 > Q(".95"))
    need(512 < 3 * Q(".95") ** 4 * 220)
    need(1 - b**2 - b**6 / (1 - b**6) > Q(".78"))
    need(8 * Q(".78") ** 4 > Q("2.9"))
    need(1 + Q("3.142") < Q(".2") * Q("2.9") ** 3)


def coefficient(t):
    def series(n):
        return sum(Q(fac(n + j), fac(j) * fac(n - j)) / (2 * p * t) ** j for j in range(n + 1))

    main = 4 * 220 * (series(6) + series(7)) / (p * 128 * lower_sqrt(Q(2)))
    need(t >= 5 and (p * (t / 2 - 1) > Q(15, 2) / t))
    upper = 4 * Q(".2") * t**8 * expneg(p * ((t * t - 3) / 4 - t))
    upper /= p**2 * (t**2 - 3) * lower_sqrt(t)
    return main + upper


def count(t):
    return 18 * (1 + t**2 / 2) ** 8


def compare(t, cap, target, double=False):
    t = Q(t)
    c = coefficient(t)
    need(c < cap)
    degree = 32 if double else 16
    a = p - (2 * degree - 15) / (2 * t)
    need(a > 0)
    value = cap * expneg(p * t) / (t**7 * lower_sqrt(t)) * count(t)
    value *= (Q("3.142") + Q(15, 2) / t) / a
    if double:
        value *= count(t + 29)
    need(value < Q(target))
    print("Radius", t, "kernel coefficient <", cap, "sum <", target)


def main():
    kernel_constants()
    compare("5.6", 24, ".41")
    compare(6, 14, ".11")
    compare(8, 9, ".001")
    compare(32, 4, ".00015", True)
    b = Q("5.6")
    need(4 * b + 8 < 32 and 4 * b + 6 < 29)
    need(2 * b**2 > 16)
    need(16 * 8 < 32**2 and 3**2 * 2 < (4 * b) ** 2)
    need(Q(31, 32) + Q(".001") < 1 - Q(".030"))
    need(2 * Q(".00015") * Q("1.11") < Q(".025") ** 2)
    print("Geometry, vacancy and energy margins pass.")


if __name__ == "__main__":
    main()
