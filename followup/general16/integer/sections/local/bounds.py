"""Rational comparisons for the finite radius argument.
Check the elementary exponential estimates by a positive series and geometric tail.
"""

from fractions import Fraction as F
from math import factorial as fac


def exp_bounds(x, n=60):
    if x < 0:
        l, h = exp_bounds(-x, n)
        return 1 / h, 1 / l
    assert 0 <= x < n
    t = F(x)
    s = sum(t**k / fac(k) for k in range(n))
    return s, s + t**n / fac(n) / (1 - t / (n + 1))


def exp_lo(x):
    return exp_bounds(x)[0]


def exp_hi(x):
    return exp_bounds(x)[1]


def report(name, x, limit):
    print(name, float(x), "<", float(limit))
    assert x < limit


def checks():
    # 3.14 < pi < 22/7
    p = F(157, 50)
    b = (p * 256) ** -4
    m = (F(22, 7) * 256) ** -4
    a = F(35, 2)
    assert (16 * p / 12) ** 2 > a
    z = 3**8 * exp_hi(-a) * a / (a - 4)
    report("dual", z, F(1, 4000))
    assert (16 * p) ** 2 > 100
    report("dense dual", 3**8 * exp_hi(-10) ** 10 * F(100, 96), F(1, 10**38))
    assert (F(1, 12) + F(1, 28)) < F(3, 25) and 16**2 * p > 28**2
    report("short dual", 2 * 8 * F(3, 25) * (1 + z), F(193, 100))
    report("no root squared", (32 * (1 + z)) ** 2 / 257, F(1999, 1000) ** 2)
    assert all((256 // k**2 + 1) * k**2 >= 260 for k in range(2, 10))
    report("stencil squared", (32 * (1 + z) * exp_hi(F(1, 256))) ** 2 / 260, F(1999, 1000) ** 2)
    report(
        "lost mass", exp_hi(-10) ** 10 * sum(F(100) ** j / fac(j) for j in range(4)), F(1, 10**37)
    )
    s = (exp_hi(1) - 1 / exp_hi(1)) / 2
    q = F(15, 64) * (s * s + F(24, 256))
    report("complex ratio", q, F(7, 20))
    report("relative error", q / (1 - q), F(3, 5))
    c = F(15, 64 * 256)
    e = 2 * 321**8 * b * c**22 * fac(25) / 6
    report("total inversion error", e, F(1, 10**33))
    n = 2**21 * 515**8 * b * exp_hi(-F(234**2, 256 * 16)) ** 16
    report("remote first shell", n, F(1, 10**76))
    report("shell ratio", F(517, 515) ** 8 * exp_hi(-F(469, 256)), F(1, 2))
    report("deficit comparison", F(15, 10**17), F(2, 5) * m * exp_lo(-F(28**2, 256)) / 256)
    report("buffer", 26**8 * F(1, 10**30), F(1, 10**18))
    report("unrestricted local", 2 * 256 * 24 / (p**4) * exp_hi(F(1, 1024)) * F(1001, 1000), 127)


if __name__ == "__main__":
    checks()
