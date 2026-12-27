"""Exact projection checks. Sturm tests and Bernstein matrices over the rationals."""

from math import comb
from functools import cache
import json
from flint import fmpq as Q, fmpq_poly as P, fmpq_mat as Matrix
from height import home, table
import estimate as E
from estimate import D, x, basis, sturm

unit = 10**12
fee = Q(386, 10**7)
zonal = basis(16, 7)
faces = [-2, -1, 0, 1]


def matrices(rows, k, L):
    assert len(rows) == L + 1
    out = []
    for j, row in enumerate(rows):
        n = k + 1 + (j == 0)
        assert len(row) == n and all(len(r) == n and all(type(v) is int for v in r) for r in row)
        m = Matrix(row)
        assert m == m.transpose()
        for d in range(1, n + 1):
            assert Matrix([r[:d] for r in row[:d]]).det() > 0
        out.append(m * Q(1, unit))
    return out


@cache
def controls(n, a, b):
    # Transform coefficients of 1,x,...,x^n to Bernstein coefficients over [a,b].
    return Matrix(
        [
            [
                sum(
                    Q(comb(i, r) * comb(j, r), comb(n, r)) * a ** (j - r) * (b - a) ** r
                    for r in range(min(i, j) + 1)
                )
                for j in range(n + 1)
            ]
            for i in range(n + 1)
        ]
    )


def kernel(matrices, T, c, X, d):
    k = len(T) - 1
    L = len(matrices) - 1
    n = k + L
    diag = P([0])
    q = 4 - x * x / 4
    poly = [Matrix(n + 1, n + 1) for _ in range(L + 1)]
    for j, (A, p) in enumerate(zip(matrices, basis(1, L, 15))):
        if j == 0:
            diag += 2 * sum(A[0, i + 1] * f for i, f in enumerate(T))
            A = Matrix([[A[i + 1, h + 1] for h in range(k + 1)] for i in range(k + 1)])
        diag += (q * Q(2, 5)) ** j * sum(
            A[i, h] * f * g for i, f in enumerate(T) for h, g in enumerate(T)
        )
        for l in range(j // 2 + 1):
            m = j - 2 * l
            # Expand Z_j^15 and (-v-tu/4)^m, where v is the negative third product.
            for r in range(m + 1):
                M = [f * x**r * q**l for f in T]
                assert max(f.degree() for f in M) <= n
                B = Matrix([[f[i] for i in range(n + 1)] for f in M])
                v = Q((-1) ** m * comb(m, r), 4**r) * Q(2, 5) ** j * p[m]
                poly[m - r] += v * (B.transpose() * A * B)

    def negative(mat):
        assert max(mat.entries()) < 0

    count = 0
    grid = [c + (X - c) * i / d for i in range(d + 1)]
    B = [controls(n, a, b) for a, b in zip(grid, grid[1:])]
    for v in faces:
        Z = Matrix(n + 1, n + 1)
        for t in reversed(poly):
            Z = Z * v + t
        for i in range(d):
            for j in range(i, d):
                if (grid[i] + grid[j]) ** 2 <= 32 - 8 * v:
                    negative(B[i] * Z * B[j].transpose())
                    count += (n + 1) ** 2
    b = 6 - 2 * c
    assert b <= X and c < b
    S = controls(n, c, b)
    W = controls(L, c, b)
    for i in range(L + 1):
        Z = Matrix(n + 1, n + 1)
        for j, t in enumerate(poly):
            Z += W[i, j] * t
        negative(S * Z * S.transpose())
        count += (n + 1) ** 2
    return diag, count


def schedule(rows):
    # Each chain covers X_* from 2 through its final X.
    assert len(rows) == 16
    for i, start, stop, end, U in [
        (2, 0, 5, 400, 4320),
        (2, 5, 6, 365, 1100),
        (0, 6, 13, 400, 2300),
        (1, 13, 16, 400, 2300),
    ]:
        last = 200
        for row in rows[start:stop]:
            cut, X, H, mode, k, L, d, tol, top = row["parameters"]
            assert mode == i and U == top and last < X and 0 <= H <= dict(table).get(last, 0)
            assert cut == (1875 if i == 2 else 1900)
            last = X
        assert last == end


def verify(row, raw):
    cut, X0, H, i, k, L, d, _, top = row["parameters"]
    assert row["denominator"] == unit and k in [4, 5] and L == 4 and 4 <= d <= 6
    c = Q(cut, 1000)
    X = Q(X0, 100)
    z = (2 * x - c - X) / (X - c)
    T = [P([1]), z]
    for j in range(1, k):
        T.append(2 * z * T[-1] - T[-2])
    M = matrices(row["matrices"], k, L)
    diag, count = kernel(M, T, c, X, d)
    h = [Q(t, unit) for t in row["h"]]
    a = [Q(t, unit) for t in row["lam"]]
    assert len(h) == 3 and len(a) == 8 and min(h + a) >= 0
    p = sum(b * f(-x) for b, f in zip(a[1:], zonal[1:])) - a[0]
    assert all(p(t) < 0 for t in faces)
    p += h[0] * D.R(-x) + h[1] * Q(3, 4) * D.W + h[2] * E.R(-x)
    sturm(-p - diag - raw[i](-x), c, X)
    offset = M[0][0, 0] + sum(a[1:]) - h[0] * Q(6318, 10) - h[1] * 2160 - h[2] * Q(19440, 43)
    if i == 2:
        assert sum(h) > 0
        margin = (h[0] * H - offset - a[0] * (top - 1)) / sum(h)
        assert margin > (60 if top == 1100 or X0 == 400 else 4)
    else:
        assert sum(h) <= Q(807, 100000)
        s, w = [(625, Q(1087, 1000)), (Q(3365, 100), Q(26, 10))][i]
        offset += (
            w + Q(725 + 31, 1000) - 3 + fee * (Q(35, 100) * 4320 + 198) - Q(62, 432000) * E.R(-4)
        )
        limit = [(top, 4320), (165, top)][i]
        margin = min((3900 * h[0] * H - s) / u - a[0] * (u - 1) - offset for u in limit)
        assert margin > Q(3, 100)
    print(
        "Mode",
        i,
        "through",
        X0,
        "controls",
        count,
        "margin greater than",
        int(10000 * margin),
        "/ 10000",
    )
    return count


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert E.R(-4) == Q(19440, 43) and D.R(-4) == Q(6318, 10)
    assert D.W == x * x * (x * x - 1) * (x * x - 4)
    for d in range(165, 4321):
        assert Q(56, 310) * D.mark(d) + fee * Q(2, 100) * 4320 * d < Q(31, 1000) * d
    assert Q(6, 1000) < Q(662, 432000) + Q(807, 100000)
    assert Q(70 - 41098 - 650 + 31, 1000) + Q(662, 100) + 4320 * Q(807, 100000) < 0
    other = Q(375, 360000) * D.W + Q(62, 432000) * E.R - fee * E.F
    raw = [E.shell() + other, D.reconstruct()[0][0] + other, P([0])]
    rows = json.loads((home / "kernels.json").read_text())
    schedule(rows)
    total = sum(verify(r, raw) for r in rows)
    print("All", len(rows), "cap certificates passed with", total, "off-diagonal coefficients")


if __name__ == "__main__":
    main()
