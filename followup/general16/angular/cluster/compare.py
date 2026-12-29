"""Compare the two independently scaled trace margins at small and large p."""

from check import table, cases
from cross import verify


def main():
    n = 0
    for case in cases():
        poly = verify(*case)
        for p in (5, 6, 7, 10, 16, 23, 101, 1009):
            y = table(p, *case)[-1]
            if y != 16 * (2 * p - 3 + case[0]) * p * int(poly(p - 5)):
                raise ArithmeticError((p, case))
            n += 1
    print(n, "comparisons agree.")


if __name__ == "__main__":
    main()
