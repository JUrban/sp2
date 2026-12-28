"""Regression checks for the hand proof in stable.pdf. Standard Python 3."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions")


def arithmetic():
    # Test the reductions for all dimensions and sample degrees through 200.
    for h in range(2, 201):
        l = h // 2 + 1
        assert (h - 1) * (h + 2) <= 5 * l * (l - 1)
    for n in range(10, 201):
        d = (n - 2) // 2
        assert 5 * (n - d - 2) >= 2 * n
        assert n**n * (2 * n) ** (d + 1) <= (2 * n) ** (4 * (n - d - 2))
    for d, s in product(range(1, 21), range(2, 11)):
        l = s - 1
        for D in [d, d - 1]:
            # Powers 0 and 1 of the last coordinate times all monomials
            # in D variables up to the remaining degree.
            count = sum(
                1 if D == 0 else comb(D + j - 1, j)
                for power in (0, 1)
                for j in range(1 if D == 0 else l - power + 1)
            )
            assert count == comb(D + l, l) + comb(D + l - 1, l - 1)
    a, b = 4, Q("6.44")
    n, r = 90, 16
    m = n - 2 * r
    factor = 1 + Q(2 * n * (n - 1), r)
    assert 2 * (b - a) - b == Q("-1.56")
    assert 3 * (b - a) - b == Q("0.88")
    assert Q("0.88") ** m * Q(m, n * (n - 1)) ** (m // 2) > Q("0.011") ** m * factor**r
    print("counts, comparisons, and the 90-contact inequality passed")


def determinant(A):
    n = len(A)
    return sum(
        (-1) ** sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n))
        * product_entries(A, p)
        for p in permutations(range(n))
    )


def product_entries(A, p):
    x = 1
    for i, t in enumerate(p):
        x *= A[i][t]
    return x


def compression():
    # Independent formula in the nonorthonormal basis e_i-e_n.
    # Its Gram matrix has determinant n. Compare with the
    # coefficient of the bordering variable in det(zI-A+tJ).
    total = 0
    for n in range(2, 5):
        pairs = [(i, j) for i in range(n) for j in range(i)]
        for edges in product((0, 1), repeat=len(pairs)):
            A = [[0] * n for _ in range(n)]
            for (i, j), a in zip(pairs, edges):
                A[i][j] = A[j][i] = a
            for z in range(n + 1):
                M = [[z * (i == j) - A[i][j] for j in range(n)] for i in range(n)]
                C = [
                    [M[i][j] - M[-1][j] - M[i][-1] + M[-1][-1] for j in range(n - 1)]
                    for i in range(n - 1)
                ]
                c = determinant(C)
                assert c == determinant([[a + 1 for a in row] for row in M]) - determinant(M)
                total += 1
    print("compression identities", total)


arithmetic()
compression()
