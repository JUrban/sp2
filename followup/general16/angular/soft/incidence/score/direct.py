"""Rational check of the weighted comparison with 280 shared contacts. Use python-flint and NumPy."""

from flint import fmpq as Q, fmpq_mpoly_ctx, fmpq_mat
import sys
from math import comb
from pathlib import Path
from itertools import combinations_with_replacement

ctx = fmpq_mpoly_ctx.get(("x", "y", "u"))
x, y, u = ctx.gens()
one = 1 + 0 * x
assert sys.argv[1:] in ([], ["other"], ["motion"])
motion = sys.argv[1:] == ["motion"]
other = sys.argv[1:] == ["other"]
b = [
    Q(1, 4320),
    Q(103, 49500),
    Q(1153, 132000),
    Q(56, 2475),
    Q(1037, 27000),
    Q(9707, 214500),
    Q(323, 9900),
    Q(323, 32175),
]


if other:
    b = [
        Q(1, 4320),
        Q(73, 35640),
        Q(89, 10560),
        Q(1193, 57024),
        Q(289, 8640),
        Q(4709, 137280),
        Q(323, 15840),
        Q(323, 61776),
    ]


def read(file):
    rows = file.read_text().splitlines()
    den = int(rows[0])
    assert len(rows) == 9
    blocks = []
    for k, line in enumerate(rows[1:]):
        t = list(map(int, line.split()))
        assert len(t) == 15 and t[0] == den
        M = [[0] * 5 for _ in range(5)]
        for w, (i, j) in zip(t, combinations_with_replacement(range(5), 2)):
            M[i][j] = M[j][i] = b[k] * Q(w, den)
        assert all(fmpq_mat([a[:n] for a in M[:n]]).det() > 0 for n in range(1, 6))
        blocks.append(M)
    return blocks


def v(a):
    return [comb(5, i) * a**i * (1 - a) ** (4 - i) for i in range(5)]


def g(a):
    return (1 + a / 2) ** 4


def price(d):
    t = 4 - d / 2
    if other:
        return (t + 4) ** 2 * (t + 2) ** 2 * t * (t * t - 1) / 1105920
    return (t + 4) ** 2 * t * t * (t * t - 1) * (t + 2) / 576000


def F(A, X, Y, d):
    a = 1 + (X + Y) / 4 - d / 8
    q = (1 + X / 2) * (1 + Y / 2)
    T = [one, a]
    for k in range(1, 7):
        T.append(((14 + 2 * k) * a * T[-1] - k * q * T[-2]) / (14 + k))
    V, W = v(X), v(Y)
    return sum(
        t * sum(p * M[i][j] * r for i, p in enumerate(V) for j, r in enumerate(W))
        for t, M in zip(T, A)
    )


sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "full"))
from check import show

if __name__ == "__main__":
    assert __debug__
    A = read(
        Path(__file__).with_name(
            "motion.txt" if motion else ("other.txt" if other else "blocks.txt")
        )
    )
    zero = 0 * x
    assert F(A, zero, zero, u) == price(u)
    print("Eight positive matrices. Contact identity.")
    c = sum(a * q for a, q in zip(v(x), A[0][0])) / b[0]
    D = 2 * g(x) * c - (1 - x) * F(A, x, x, zero) - (1 - x / 2) * (1 + x / 2) ** 3
    D -= (Q(7, 8) if other else Q(21, 25)) * (1 - x) ** 3 * g(x) ** 2
    show(
        D - (Q(1, 10000) if motion else Q(1, 50) if other else Q(3, 100)) * x * g(x) ** 2,
        "diagonal with bonus",
    )

    def qr(i):
        return (
            1 - Q(53, 50) * i + Q(16, 25) * i**2 - Q(9, 25) * i**3 if motion else 1 - i + i * i / 2
        )

    def cy(i, j, k):
        return (
            (1 - i)
            * (1 - j)
            * g(k)
            * (
                F(A, i, j, 4 + 2 * k)
                - g(i) * g(j) * (Q(1, 320) if other else Q(3, 1000)) * qr(i) * qr(j) * (1 - k) ** 4
                + Q(1, 100000000 if motion else 10000000) * (i + j + k * (1 - k))
            )
        )

    show(-cy(x, y, u) - cy(y, u, x) - cy(u, x, y), "triangle")
    for low, high in [(6, 8), (8, 10), (10, 12), (12, 16 + 4 * x + 4 * y)]:
        d = low + (high - low) * u
        e = 2 if other and low == 8 else 5
        target = g(x) * g(y) * price(d) * (1 - x) ** e * (1 - y) ** e
        show(
            target
            - F(A, x, y, d)
            - Q(1, 100000000 if motion else 10000000) * (x + y) * g(x) * g(y),
            f"opposite chord from {low}",
        )
