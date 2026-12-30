"""Cyclic transfer with a common-neighbor charge. Exact polynomial check."""

import numpy as np
from flint import fmpq as Q, fmpq_mpoly_ctx, fmpq_mat
from math import comb
from pathlib import Path
from itertools import combinations_with_replacement


def read(where="data.txt"):
    rows = Path(where).read_text().splitlines()
    assert len(rows) == 17 and int(rows[0]) == 10**9
    l, p = ([Q(int(t), 10**9) for t in r.split()] for r in rows[1:3])
    assert len(l) == 4 and len(p) == 2 and min(p) > 0
    A = []
    for row in rows[3:]:
        data = list(map(int, row.split()))
        assert len(data) == 10
        M = [[0] * 4 for _ in range(4)]
        for (i, j), a in zip(combinations_with_replacement(range(4), 2), data):
            M[i][j] = M[j][i] = Q(a, 10**9)
        L = M if A else [[Q(1), *l]] + [[u, *r] for u, r in zip(l, M)]
        for k in range(1, len(L) + 1):
            assert fmpq_mat([r[:k] for r in L[:k]]).det() > 0
        A.append(M)
    return A, l, p


ctx = fmpq_mpoly_ctx.get(("x", "y", "u"))
x, y, u = ctx.gens()
one = 1 + 0 * x


def v(t):
    return [comb(3, j) * t**j * (1 - t) ** (3 - j) for j in range(4)]


def kernel(A, a, b, z):
    V, W = v(a), v(b)
    Q0 = (1 + a / 2) * (1 + b / 2)
    T = [one, z]
    for k in range(1, 13):
        T.append(((14 + 2 * k) * z * T[-1] - k * Q0 * T[-2]) / (14 + k))
    return sum(
        t * sum(M[i][j] * p * q for i, p in enumerate(V) for j, q in enumerate(W))
        for t, M in zip(T, A)
    )


def data(A, l, p, N=8049, lam=8315, cap=576):
    def R(t):
        return (1 + t / 2) ** 5

    pay = p[0] * (1 - x) ** 6 + p[1] * (1 - x) ** 9
    D = kernel(A, x, x, 1 + x / 2)
    L = sum(vi * u for vi, u in zip(v(x), l))
    # multiply through by R and denominator of w/phi
    f = 1 + x / 20 + 17 * x * x / 50
    diag = ((1 - x) * D + R(x) * (cap * pay - 2 * lam * L)) * f + Q(lam**2, N) * R(x) * (
        1 - x / 2
    ) * (1 - x * x / 3)
    z = (1 + x + y - (5 + 2 * x + 2 * y) * u) / 4
    far = kernel(A, x, y, z)
    near = (1 - x) * (1 - y) * R(u) * kernel(A, x, y, (2 + x + y - u) / 4)
    minus = -(1 - x) * R(y) * R(u) * pay * (1 - 5 * (y + u) / 3) ** 2
    return diag, far, near, minus


from runpy import run_path

lib = run_path(str(Path(__file__).resolve().parents[1] / "whole" / "check.py"))
split = lib["split"]


def control(P, pad=None):
    if pad:
        top = one
        for t, n, d in zip((x, y, u), pad, P.degrees()):
            assert int(d) < n
            top *= t ** (n - 1)
        # pad by degree elevation. Highest joint monomial absent
        assert (18, 18, 18) not in P.to_dict()
        assert tuple(pad) == (19, 19, 19)
        A = lib["control"](P + top, 29)
        A[-1, -1, -1] -= 1 << 29
    else:
        A = lib["control"](P, 29)
    assert np.abs(A).max() < 1 << 57
    return A


unit = 1 << 62


def cover(A, box=None, h=0, mode=0, hinges=None):
    if box is None:
        box = [(0, unit)] * A.ndim
    if mode == 2:
        mask = [5 * (box[(i + 1) % 3][1] + box[(i + 2) % 3][1]) <= 3 * unit for i in range(3)]
        B = sum((H for j, H in enumerate(hinges) if H is not None and mask[j]), A)
        if B.max() <= 0:
            return 1, h
    else:
        B = A
        if B.max() < 0:
            return 1, h
    scores = []
    assert h < 62, (h, B.max(), [tuple(v / unit for v in b) for b in box])
    for k, n in enumerate(B.shape):
        m = np.moveaxis(B, k, 0)
        r = (m[1:] >= int(mode == 2)) | (m[:-1] >= int(mode == 2))
        scores.append(n * int(abs((m[1:] - m[:-1])[r]).max()))
    if mode == 2:
        for i, H in enumerate(hinges):
            if (
                H is not None
                and not mask[i]
                and 5 * sum(box[j][0] for j in range(3) if i != j) < 3 * unit
            ):
                # concentrating on an omitted hinge
                j = max((k for k in range(3) if k != i), key=lambda k: box[k][1] - box[k][0])
                scores[j] = max(scores[j], int(abs(H[B > 0]).max()))
        hinges = [
            None if mask[i] or 5 * sum(box[j][0] for j in range(3) if j != i) >= 3 * unit else H
            for i, H in enumerate(hinges)
        ]
    k = scores.index(max(scores))
    a, b = box[k]
    L, R = split(B, k)
    H1 = H2 = None
    if mode == 2:
        H1, H2 = zip(*(split(H, k) if H is not None else (None, None) for H in hinges))
    p, q = cover(L, box[:k] + [(a, (a + b) // 2)] + box[k + 1 :], h + 1, mode, H1)
    r, s = cover(R, box[:k] + [((a + b) // 2, b)] + box[k + 1 :], h + 1, mode, H2)
    return p + r, max(q, s)


def run(f, N=8049):
    d, f, u, m = data(*read(f), N)
    D, F = control(d), control(f)
    print("base", int(D.max()), int(F.max()), D.shape, F.shape, flush=True)
    print("diagonal", cover(D), flush=True)
    print("far", cover(F, mode=1), flush=True)
    L = control(u, pad=(19,) * 3)
    H = control(m, pad=(19,) * 3)
    S = lambda X: [X, X.transpose(2, 0, 1), X.transpose(1, 2, 0)]
    print("near", L.max(), H.max(), flush=True)
    print("near", cover(sum(S(L)), mode=2, hinges=S(H)), flush=True)


if __name__ == "__main__":
    assert __debug__
    run("data.txt")
