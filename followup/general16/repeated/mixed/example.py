"""Verify the elementary mixed example, angle constants and lattice scales."""

from fractions import Fraction as Q
from math import gcd
from itertools import product


def main():
    a, b = Q(22, 3), Q(7)
    values = {
        (a * i * i + b * j * j) % 4 for i in range(-24, 25) if i % 6 in (0, 1, 5) for j in range(4)
    }
    assert values == {0, Q(10, 3), 3, Q(7, 3)}
    assert all((6 * i + j) ** 2 % 12 == j * j % 12 for i in range(12) for j in (-1, 0, 1))
    print("mixed example residues mod four", *map(str, sorted(values)))

    # Rational diagonal metric.  Enumerate one-dimensional factors directly.
    rows = 0
    for p, r in product(range(1, 21), range(1, 16, 2)):
        if gcd(p, r) > 1:
            continue
        gram = Q(p, r)
        K = next(k for k in range(1, 4 * r + 1) if (k * gram / 2).denominator == 1)
        G = next(k for k in range(1, 4 * r + 1) if (2 * k * gram).denominator == 1)
        H2 = K // G
        J = K * gram / 2
        assert J.denominator == 1 and G == r and H2 in (1, 2)
        assert G * G * gram == 2 * G * J / H2
        assert G * K * gram == 2 * G * J
        rows += 1
    print(rows, "one dimensional checks of the odd quotient and covolume")
    # Also include a plane with a half-integral inner product.
    # Gram [[2,1/2],[1/2,2]], K=4 Z^2, dual index J=15.
    det = Q(15, 4)
    assert 4 * 4 * det / 4 == 15 and det == Q(4 * 15, 16)
    assert all((2 * x * x + x * y + 2 * y * y) % 1 == 0 for x, y in product(range(4), repeat=2))
    print("binary plane with exponent four, determinant", det)

    assert Q(141422, 100000) ** 2 > 2
    assert Q(307921, 100000) ** 2 > Q(256, 27)
    assert Q(141422 + 307921, 100000) < Q(4494, 1000)
    for a, d in [(19, 144), (4, 640)]:
        assert 257 * (16 - Q(79, a * d)) ** 2 > 256**2
    assert 16 - Q(1, 144) - Q(4494, 1000) > 11
    print("gap checks passed")


if __name__ == "__main__":
    main()
