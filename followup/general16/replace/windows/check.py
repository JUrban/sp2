"""Replay the small arithmetic tests in windows.pdf with standard Python."""

from math import comb
from fractions import Fraction


def require(cond):
    if not cond:
        raise ArithmeticError()


def main():
    a = [17920, 3577, 2816, 761, 0, -7, 0, -7, 0, -7, 0, -7, 0, -7, -1792, -1799]
    b = [70, 63, 36, 25, 10, 6, 0, 0, 0, 1, 4, 3, 6, 0, 0, 0]
    for j in range(16):
        ans = sum(
            (-1) ** x * comb(j, x) * comb(15 - j, y) * a[x + y]
            for x in range(j + 1)
            for y in range(16 - j)
        )
        require(ans == 8192 * b[j])
    require(b[0] > 0 and b[1] > 0 and min(b) >= 0)
    require(max(a[4:]) <= 0 and max(a[5::2]) < 0)
    require(a[0] * (1 << 15) == b[0] * 8192 * 1024)
    print("binary length 15 bound 1024, common parity and balance")
    require(2048 * 16 == 2**15 and 2048 * 32 == 2**16)
    require(comb(15, 2) == 35 * 3 and 14 == 7 * 2)
    require(4 - (2 - Fraction(1, 80)) ** 2 < Fraction(1, 20))
    for x in (Fraction(1, 10), Fraction(1, 2)):
        require(x * (Fraction(3, 5) - x) == Fraction(1, 20))
    require((2 - Fraction(2, 10)) ** 2 > 3)
    print("strip counts, covering and 1/80 tolerance PASS")


if __name__ == "__main__":
    main()
