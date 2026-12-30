"""Check both signs of the chord polynomial. Requires python-flint and NumPy."""

from pathlib import Path
import runpy
from flint import fmpq as Q, fmpq_mat
from itertools import combinations_with_replacement

root = Path(__file__).resolve().parent
proof = runpy.run_path(str(root.parent / "full/check.py"))
b, x, y, u, price, show = [proof[k] for k in ("b", "x", "y", "u", "price", "show")]


def matrices():
    M = []
    for row in (root / "radial.txt").read_text().splitlines():
        p = list(map(int, row.split()))
        assert p[0] == 10**11 and len(p) == 6
        A = [[0] * 3 for _ in range(3)]
        for t, (i, j) in zip(p, combinations_with_replacement(range(3), 2)):
            A[i][j] = A[j][i] = Q(t, p[0])
        assert all(fmpq_mat([a[:n] for a in A[:n]]).det() > 0 for n in (1, 2, 3))
        M.append(A)
    assert len(M) == 8
    return M


def F(A, X, Y, d):
    v = 1 + (X + Y) / 160 - d / 8
    g = (1 + X / 80) * (1 + Y / 80)
    T = [0 * x + 1, v]
    for k in range(1, 7):
        T.append(((14 + 2 * k) * v * T[-1] - k * g * T[-2]) / (14 + k))
    return sum(
        t * c * sum(X**i * h * Y**j for i, row in enumerate(m) for j, h in enumerate(row))
        for t, c, m in zip(T, b, A)
    )


if __name__ == "__main__":
    assert __debug__
    A = matrices()
    assert F(A, 0 * x, 0 * x, u) == price(u)
    print("Eight positive definite matrices, contact identity")
    h = sum(t * x**i for i, t in enumerate(A[0][0]))
    diag = 2 * h - F(A, x, x, x * 0)
    z = x / 40
    show((1 + z / 2) ** 5 * (diag - z / 50) - (1 - z) * (1 - z / 2), "diagonal")
    d = 4 + (12 + (x + y) / 10) * u
    show(price(d) - F(A, x, y, d) - (x + y) / 200000000, "chord")
