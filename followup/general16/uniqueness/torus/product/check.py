"""Arithmetic checks for even.tex and spectral/both.tex.

Use Python 3.10+ and SymPy. The finite examples test the count identities
on fractional weights, including degeneracies of vertices. The scalar
calculations are polynomial identities or rational interval comparisons.
"""

from fractions import Fraction as F
import random

import sympy as sp


def finite(a, seed):
    rng = random.Random(seed)
    L = 2**a
    t = F(L, 16)

    def odd(v):
        return (v & (v >> a) & (L - 1)).bit_count() & 1

    def sign(v):
        return 1 - 2 * odd(v)

    def chi(v, x):
        return sign(v) * sign(x) * sign(v ^ x)

    D = [v for v in range(L**2) if odd(v)]
    items = rng.sample(range(L**2), min(7, L**2))
    X = {i: F(rng.randrange(1, 9), 8) for i in items}
    if seed % 3 == 0:
        X = {i: F(1) for i in items}
    R = {v: sum(X[i] * X.get(i ^ v, 0) for i in items) for v in D}
    Y = {v: sum(chi(v, i) * X[i] for i in items) for v in D}
    Z = {v: sum(chi(v, i) * X[i] * X.get(i ^ v, 0) for i in items) for v in D}
    N = sum(X.values()) / t
    U = B = A = K = para = cross = 0
    for x in items:
        for y in items:
            xy = X[x] * X[y] / t**2
            if odd(x ^ y):
                B += xy
            else:
                U += xy
            for z in items:
                xyz = xy * X[z] / t
                if not odd(x ^ y) and odd(x ^ z) and odd(y ^ z):
                    A += xyz
                    para += xyz * X.get(x ^ y ^ z, 0)
                if odd(x ^ y):
                    cross += xyz * sign(x ^ z) * sign(y ^ z)
                    for w in items:
                        if odd(z ^ w):
                            K += (
                                xyz
                                * X[w]
                                / t
                                * sign(x ^ z)
                                * sign(y ^ z)
                                * sign(x ^ w)
                                * sign(y ^ w)
                            )
    assert cross == N * B - 4 * A
    assert sum(R[i] * R[j] * chi(i, j) for i in D for j in D) == K * t**4
    assert sum(R[v] ** 2 + Z[v] ** 2 for v in D) == 4 * t**3 * para
    assert sum(Y[v] * Z[v] for v in D) == -cross * t**3
    assert sum(Y[v] ** 2 for v in D) == 8 * t**3 * (
        16 / t * sum(x**2 for x in X.values()) - 2 * U + N * N
    )
    assert K >= B**2 - 16 * B - 8 * (N - 4) * A
    assert N * A <= U * B
    assert sum(R[v] ** 2 for v in D) / t**3 >= K / 8
    C = N - U
    assert (
        N * (N + 1) * (N * N - 7 * N - 24)
        + (10 * N * N + 2 * N - 56) * C
        + (9 + 16 / N) * C * C
        <= 0
    )


def algebra():
    N, C = sp.symbols("N C")
    s = sp.sqrt(145)
    U = N - C
    B = N**2 - U
    n = (7 + s) / 2
    beta = 1 / (4 * n)
    a = sp.Rational(1, 4)
    raw = (
        (N + 8 * a) * U * B / N
        + 2 * B
        - B**2 / 8
        - 2 * a * N * B
        + 8 * a**2 * (16 * N - 2 * U + N**2)
    )
    assert (
        sp.expand(
            8 * raw
            + N * (N + 1) * (N**2 - 7 * N - 24)
            + (10 * N**2 + 2 * N - 56) * C
            + (9 + 16 / N) * C**2
        )
        == 0
    )
    h = (145 + 9 * s) / 16
    j = (23 + 31 * s) / 2304
    k = (629 + 109 * s) / 1152
    p = (923 + 67 * s) / 1152 * N**2 - (20 + s) / 12 * N - 2
    test = (
        B**2 / 8
        + 2 * beta * N**2 * B
        - 2 * B
        - (1 + 8 * beta) * U * B
        - 8 * beta**2 * N**2 * (16 * N - 2 * U + N**2)
    )
    expansion = (
        h * N * (N - n) + N * (N - n) ** 2 * (j * N + k) + p * C + (20 + s) / 24 * C**2
    )
    assert sp.simplify(sp.expand(test - expansion)) == 0
    assert sp.discriminant(p + (N - n) ** 2 / 8, N) < 0
    assert 152 < 16 * n < 153
    assert (sp.Rational(3, 4) ** 8) * n < sp.Rational(9532, 10000)
    print("Ordinary inequality, formal decomposition and density comparison passed.")


def modular():
    z = sp.Symbol("z")
    a = sp.symbols("a:5")

    def form(x, y):
        return sum(a[i] * x ** (4 - i) * y**i for i in range(5)).expand()

    x = 1 + 8 * z + 24 * z**2
    y = 16 * z
    f = form(x, y)
    sols = sp.solve([f.coeff(z, i) - (i == 0) * 1 for i in range(3)], a[:3])
    g = form(x, x.subs(z, -z))
    rho = g.coeff(z, 0)
    b = g.coeff(z, 1)
    assert (a[4] + rho + b / 16 - sp.Rational(1, 8)).subs(sols).expand() == 0
    print("Theta coefficients", sols)
    print("Third cusp identity passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for a in range(1, 5):
        for seed in range(4):
            finite(a, seed)
    print("Checked finite identities and comparisons on 16 examples.")
    algebra()
    modular()
