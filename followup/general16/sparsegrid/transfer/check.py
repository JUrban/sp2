"""Rational comparisons for one outer coset and large inner counts."""

from fractions import Fraction as F


def verify(statement):
    if not statement:
        raise ArithmeticError("check failed")


def main():
    worst = F(99)
    for m in range(1, 30):
        for k in range(1, m + 1):
            ell = m - k
            e = min(ell * ell // 4, 10 if m == 29 else 16)
            d = F(4 * (96 - 2 * ell) ** 2, 320 + 64 * k - k * ell)
            slack = d - 16 - F(512 - 16 * m + e, 32 + k)
            verify(slack > 0)
            if slack < worst:
                worst, at = slack, (m, k, ell, e)
    print("435 comparisons. Least slack", worst, "at (m,k,l,e)", at)
    # A cap group of size p in the case of two singleton roots.
    for p in range(17):
        t = min(p, int((16 + F(p * (16 - p), 2) - p) // 3))
        verify(7 * t <= 32 * (16 - p))
        if p < 16:
            verify(7 * t < 32 * (16 - p))
    print("Cap comparisons passed.")


if __name__ == "__main__":
    main()
