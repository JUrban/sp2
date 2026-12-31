"""Exact comparisons in the binary plane proof. Only Python's standard library."""

from fractions import Fraction as Q
from math import factorial, isqrt


def sine(t):
    x = Q(314159, 100000) * abs(t - round(t))
    return sum((-1) ** j * x ** (2 * j + 1) / factorial(2 * j + 1) for j in range(6))


prices = [(Q(6, 5), Q(447, 100)), (Q(3, 2), Q(495, 100))]


def price(t, u):
    return min(sine(2 * u) / 2, (t + sine(3 * u)) / 4, t / 3)


def costs():
    for t, b in prices:
        for i in [0, 1, 2]:
            s = sum(price(t, Q(3 * j + i, 48)) for j in range(16))
            assert s > b
            print("price", t, "shift", Q(i, 3), "at least", int(10**6 * s), "/ 1000000")


def other(a, b):
    # large orders and half-integral classes. In this cell s is a lower bound.
    s = max(h - t * (16 - a) for t, h in prices)
    if a >= 15:
        d = 16 - a
        s = max(s, (a - d / (1 - 6 * d / (a - 8))) / 2)
    assert 0 < s <= a / 2
    return (2 + 1 / (a - 8)) / (1 + 2 * s * s / b)


def adjacent(a):
    t = max(Q(0), a - Q(40, 3))
    n = 10**6
    m = (1 + t**2) * n**2
    e = (Q(1 + isqrt(int(m)), n) - t) / 2
    assert e * (e + t) >= Q(1, 4)
    if a <= Q(128, 9):
        return e + 1 / (2 * (a - Q(32, 3))) + 1 / a
    if a <= Q(512, 35):
        return e * 2
    if a <= Q(136, 9):
        return e
    return 0


def compare(n=1000):
    for x, y in [(12990, 14000), (14000, 14629), (14629, 15000), (15000, 15600)]:

        def gap(i):
            a = Q(i, n)
            b = a + Q(1, n)
            return 16 - b - adjacent(a) - other(a, b)

        v, i = min((gap(i), i) for i in range(x, y))
        print("cells", x, y, "minimum at", i, "gap at least", int(v * 10**6), "/ 1000000")
        assert v > Q(1, 50)
    # Maximum per direction at most 1/2, plus the charge in the opposite half.
    assert Q(512, 35) == (64 + Q(64, 7)) / 5
    assert Q(136, 9) == (32 + Q(40, 3)) / 3
    assert Q(128, 9) == 8 / (1 - Q(7, 16))


if __name__ == "__main__":
    costs()
    compare()
