"""Independent rational bounds for the cutoff in short.tex."""

from fractions import Fraction as Q
from math import factorial


def atan_bounds(m, n):
    s = sum(Q((-1) ** i, m ** (2 * i + 1) * (2 * i + 1)) for i in range(n))
    t = s + Q((-1) ** n, m ** (2 * n + 1) * (2 * n + 1))
    return min(s, t), max(s, t)


def bessel(x, n):
    return sum(
        (-x * x / 4) ** i * factorial(8) / factorial(8 + i) / factorial(i) for i in range(n + 1)
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    # pi/4 = 4 arctan(1/5)-arctan(1/239).
    pi_lower = 16 * atan_bounds(5, 12)[0] - 4 * atan_bounds(239, 4)[1]
    assert pi_lower > Q("3.14159")
    x = Q("12.2252")
    assert x * x < 4 * 17 * (8 + 17)
    assert bessel(x, 16) < -Q(4, 10**7)
    assert x * x < 4 * Q("3.14159") ** 2 * Q("3.786")
    print("Bessel partial sum < -4/10^7 at", x)
    print("j_8,1^2 / (4 pi^2) < 3.786")
    assert (Q(1, 16) - Q(15, 256)) * Q(256, 15) ** 2 == Q(256, 225)
    print("diffraction loss factor", Q(256, 225))
