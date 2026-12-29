"""Integer and rational checks of constants. No optimization or external package."""

from fractions import Fraction as Q
import sys


def check(d, v):
    assert d >= 1 and 0 < v <= 1
    L = 10**6 * d / v
    w = 4 * (32 * L) ** d / v
    K = -(-w // 1)
    T = 10 * d * K
    D = (2 * T**2) ** d
    H = 1000 * L * K**2
    eps = 1 / (10**4 * d * D * H)
    z = eps * H
    R = 100 * T

    assert D.bit_length() + 2 < K and K > L
    assert 4 * eps <= 1 / L
    assert R >= L >= d and 84 * d / L < v / 2
    assert 2 * (1 + Q(1, R)) + 4 / L < 4
    assert 8 * Q(1, 100 * K) < Q(1, K)
    assert 3 * (2 + 32 * L) <= 100 * L
    assert v * (32 * L) ** (-d) >= Q(4, K)
    assert 4 * K + 1 <= 2 * T
    # Products between steps, residuals, net points and actual sites.
    J = 10 * L
    step_square = 2 * K * 100 * L + (2 * K) * (2 * K - 1) * J
    step_times_residual = 2 * K * (1 + K) * J
    residual_difference = 1 + step_square + 4 * K * J
    assert max(step_square, step_times_residual, residual_difference) <= H

    assert 3 * z < 1 and 2 * K * d <= Q(1, 5) * T
    assert (Q(4, 5) * T) ** 2 - d * z >= Q(T**2, 2)
    assert (Q(6, 5) * T) ** 2 + d * z <= 2 * T**2
    assert Q(6, 5) * T * 2 * T + d * z <= 3 * T**2
    assert (36 * d + 12 * d) <= 50 * d
    assert (200 * d + 1) * z < Q(1, D)
    assert 2 * d + 2 * 4 * d <= 10 * d
    motion = 10 * d * z / R
    assert 100 * d * z / R < 1
    assert (4 * R + 2 * motion) * (2 * motion) <= 100 * d * z < Q(1, D)

    if d == 16:
        # pi > 3, 3^8 / 8! > 1/8.
        assert 8 * 3**8 > 40320
        b = 1000 * T
        assert R + b > 2 * (R + 1)
        assert Q(2**16, 8) > 16 and b > 16 * T + 3
        assert 200 * K * 32 == 6400 * K
    return K, T, D, eps


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run with assertions enabled")
    for d in (1, 2, 8, 15, 16, 24, 48):
        for v in (Q(1), Q(1, 256), Q(7, 10003)):
            check(d, v)
    K, T, D, eps = check(16, Q(1, 256))
    print("Sample parameter checks passed, including dimension 16.")
    print("K =", K)
    print("b =", 1000 * T)
    print("C =", 6400 * K)
    print("Bit length of D =", D.bit_length())
    print("Bit length of 1/epsilon =", eps.denominator.bit_length())
    for name, val in [("b", 1000 * T), ("C", 6400 * K), ("1/epsilon", eps.denominator)]:
        k = val.bit_length() * 30103 // 100000
        while 10**k > val:
            k -= 1
        assert 10**k <= val < 10 ** (k + 1)
        print(name, "between powers of ten", k, "and", k + 1)
