"""Exact projection inequalities for common neighbors."""

import numpy as np
from pathlib import Path
from flint import fmpq as Q, fmpq_mpoly_ctx, fmpq_mat
from itertools import combinations_with_replacement
from math import comb
import sys
import runpy

bound = runpy.run_path(str(Path(__file__).resolve().parents[1] / "whole/check.py"))
control, split = bound["control"], bound["split"]
ctx = fmpq_mpoly_ctx.get(("x", "y", "u"))
x, y, u = ctx.gens()
one = 1 + 0 * x


def read(where, r, m):
    rows = Path(where + ".txt").read_text().splitlines()
    den = int(rows[0])
    assert len(rows) == m + 1 and den == 76 * 10**8
    A = []
    for k, row in enumerate(rows[1:]):
        M = [[0] * (r + 1) for i in range(r + 1)]
        a = list(map(int, row.split()))
        assert len(a) == (r + 1) * (r + 2) // 2
        for (i, j), v in zip(combinations_with_replacement(range(r + 1), 2), a):
            M[i][j] = M[j][i] = Q(v, den)
        start = int(k >= 5)
        if start:
            assert not any(M[0])
        for h in range(start + 1, r + 2):
            assert fmpq_mat([g[start:h] for g in M[start:h]]).det() > 0
        A.append(M)
    return A


def polys(A, H, p):
    r = len(A[0]) - 1

    def V(t):
        return [comb(r, i) * t**i * (1 - t) ** (r - i) for i in range(r + 1)]

    def F(a, b, z):
        q = (1 + H * a / 3) * (1 + H * b / 3)
        T = [one, z]
        for k in range(1, len(A)):
            T.append(((13 + 2 * k) * z * T[-1] - k * q * T[-2]) / (13 + k))
        return one + sum(
            t * sum(M[i][j] * s * w for i, s in enumerate(V(a)) for j, w in enumerate(V(b)))
            for t, M in zip(T[1:], A)
        )

    assert F(one - 1, one - 1, u) == (3 * u - 1) * (119 * u * u + 68 * u + 5) ** 2 / 128
    D = 576 - (1 - x) ** p * F(x, x, 1 + x * H / 3)
    assert D == x * (D // x)
    s = H * (x + y)
    z = (1 - u) * (1 + s / 2 + s * s / 8) / 3 - u * (1 + s / 6)
    return -(D // x), F(x, y, z)


def visit(A, box=None, h=0):
    if A.max() < 0:
        return 1, h
    if box is None:
        box = [(0.0, 1.0)] * A.ndim
    M = A >= 0
    if A.ndim == 3 and box[0][0] == box[1][0] == 0.0:
        M[0, 0, :] = False
        if not M.any():
            return 1, h
    assert h < 85 and not M[tuple(slice(None, None, n - 1) for n in A.shape)].any(), (h, box)
    scores = []
    for i, n in enumerate(A.shape):
        m = np.moveaxis(A, i, 0)
        t = np.moveaxis(M, i, 0)
        diff = (m[1:] - m[:-1])[t[1:] | t[:-1]]
        scores.append(n * int(abs(diff).max()))
    k = scores.index(max(scores))
    a, b = box[k]
    L, R = split(A, k)
    p, q = visit(L, box[:k] + [(a, (a + b) / 2)] + box[k + 1 :], h + 1)
    r, s = visit(R, box[:k] + [((a + b) / 2, b)] + box[k + 1 :], h + 1)
    return p + r, max(q, s)


cases = {"linear": (2, 7, Q(7, 20), 1), "square": (4, 9, Q(3, 5), 2)}
if __name__ == "__main__":
    assert __debug__
    for f, (r, m, H, p) in cases.items():
        P = polys(read(f, r, m), H, p)
        for name, T in zip(["diagonal", "distinct"], P):
            A = control(T, 31)
            print(f, name, "degrees", T.degrees(), "leaves and depth", visit(A), flush=True)
