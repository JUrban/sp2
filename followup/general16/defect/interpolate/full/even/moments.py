"""Exact finite checks of the rank calculation. Python standard library only."""

from fractions import Fraction as F
from math import comb


def determinant(rows):
    a = [list(row) for row in rows]
    det = F(1)
    for k, row in enumerate(a):
        if not row[k]:
            i = next(i for i in range(k + 1, len(a)) if a[i][k])
            a[i], a[k] = row, a[i]
            row = a[k]
            det = -det
        det *= row[k]
        for x in a[k + 1 :]:
            if x[k]:
                c = x[k] / row[k]
                for j in range(k, len(x)):
                    x[j] -= c * row[j]
    return det


def beta_term(k, j):
    # (1/2) integral_0^1 u^(2j) * ((1-u^2)/4)^k du.
    v = F(1, 2 * (2 * j + 1))
    for i in range(1, k + 1):
        v *= F(i, 2 * (2 * i + 2 * j + 1))
    return v


def check(r, e):
    n = 2 * r + e
    # From 2 atanh(v)/v = 2+B, v^2=H/(4+H)
    B = [
        sum(
            (
                F(2 * (-1) ** (k - j) * comb(k - 1, j - 1), 4**k * (2 * j + 1))
                for j in range(1, k + 1)
            ),
            F(0),
        )
        for k in range(n)
    ]
    g = []
    for k in range(n):
        g.append((B[k] + (2 if k == 0 else -g[-1])) / 4)
    one = [F(int(i == 0)) for i in range(n)]

    def shift(a, i):
        return [F(0)] * i + a[: n - i]

    rows = [shift(one, i) for i in range(r)] + ([g] if e else []) + [shift(B, i) for i in range(r)]
    lhs = determinant(rows)
    h = r + e
    matrix = [[beta_term(i + j, 1 - e) for j in range(h)] for i in range(h)]
    rhs = determinant(matrix)
    assert rhs > 0
    assert lhs == rhs * (-1) ** (h * (h - 1) // 2)
    if r in [0, 1, 2, 4, 8, 16]:
        print(
            "r",
            r,
            "e",
            e,
            "matrix",
            n,
            "sign",
            1 if lhs > 0 else -1,
            "denominator bits",
            lhs.denominator.bit_length(),
        )
    return n


if __name__ == "__main__":
    assert determinant([]) == 1
    sizes = [check(r, e) for r in range(25) for e in [0, 1]]
    assert sorted(sizes) == list(range(50))
    print("verified exact determinants for sizes zero through 49")
