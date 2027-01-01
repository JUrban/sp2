"""Small rational calculations for the signed two-shell cap."""

from fractions import Fraction as Q


def coefficients(factors):
    # Multiplication by 11t+c in the normalized Gegenbauer basis for R^15.
    a = [Q(1)]
    for c in factors:
        b = [Q(0)] * (len(a) + 1)
        for i, t in enumerate(a):
            b[i] += c * t
            b[i + 1] += 11 * t * Q(13 + i, 13 + 2 * i)
            if i:
                b[i - 1] += 11 * t * Q(i, 13 + 2 * i)
        a = b
    assert min(a) > 0
    return sum(a) / a[0], a[1] / a[0]


def margins(M, g, k, c, bound):
    # Max of A*n + sqrt(D*n*(M-n)) on [0,M] is M*(A+sqrt(A*A+D))/2.
    A = 1 - c * k / 2
    D = Q(11, 4) * c * c * k * (8 - k) / g
    x = 2 * bound / M - A
    assert x > 0 and x * x > A * A + D
    return x * x - A * A - D


def main():
    H, J = coefficients([Q(33, 4), Q(33, 4), Q(43, 20), Q(43, 20), -3])
    print("Euclidean mass and linear coefficient", H, J)
    assert H < 316 and J > 11
    G = coefficients([11, 9, 3, 1, -3])
    F = coefficients([11, 3, 1, -3])
    print("discrete degree five", G[0], G[1])
    print("discrete degree four", F[0], F[1])
    assert G[0] < 296
    B = [296, 261, Q(2251, 10), 186, 142, 100, 62, 29]
    for k in range(8):
        D = Q(300 * (8 - k), 8)
        assert B[k] <= D + Q(k == 2, 5)
        m = margins(*(G if k <= 2 else F), k, Q(2, 5), B[k])
        print("k", k, "positive rational margin", m)
    assert Q(30, 300) - Q(4, 5 * 300) * Q(9, 2) == Q(11, 125)
    assert Q(4, 5 * 300) * Q(219, 800) == Q(73, 100000)
    assert Q(30, 295) / Q(11, 125) - 1 > Q(31, 200)
    print("PASS")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
