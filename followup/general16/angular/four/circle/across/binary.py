"""Additional necessary matrix tests for a real set on the 1/8 angle grid."""

import numpy as np
from itertools import permutations
from scipy import sparse
from search import eye
from refit import unlabel


def discrepancy(r):
    V = unlabel(r.rep, r.t)
    S = np.zeros((4, 4, len(V)), int)
    for k, (i, j) in enumerate([(i, j) for i in range(4) for j in range(i)]):
        S[i, j] = S[j, i] = V[:, k]
    for i, j, k, l in permutations(range(4)):

        def f(u):
            x, y = abs(S[i, u]), abs(S[j, u])
            a = S[i, j]
            pro = S[i, u] * S[j, u] * a
            L = [(((x == 1) & (y == b)) | ((x == b) & (y == 1))) for b in (0, 2, 4)]
            return np.array(
                [L[0], L[1] & (pro >= 0), L[2] & (pro >= 0), L[1] & (pro < 0), L[2] & (pro < 0)],
                float,
            )

        yield abs(S[i, j]), f(k), f(l)


def block(A, rank, mode, pairs, factor, freq=0):
    r, n = A.r, A.N
    d = 1 + sum((3 if i == 0 else 5) for i in pairs)
    H = np.zeros((d, d, r.kq))
    limit = 2 ** (rank // 2) * factor
    for a, s, t in discrepancy(r):
        Z = 1.0 if not freq else (a**2 / 4.0 - 1.0) / 15.0
        H[0, 0] += Z * ((a == 1) * 2.0 - 1.0) / limit + (1.0 - 1.0 / limit) / (n - 1)
        index = 1
        for i in pairs:
            e = (a == i) * Z
            h = 3 if i == 0 else 5
            J = slice(index, index + h)
            index += h
            H[0, 0] += e
            H[0, J] += s[:h] * e
            H[J, 0] += s[:h] * e
            V = s[:, None] * t[None, :] * (n - 3) + s[:, None] * np.eye(5)[:, :, None]
            H[J, J] += V[:h, :h] * e / (n - 2)
    assert np.max(abs(H - H.transpose(1, 0, 2))) < 1.0e-10
    i, j = np.tril_indices(d)
    row = H[i, j, :] * (np.where(i == j, 1.0, np.sqrt(2.0)) / 24.0)[:, None]
    A.block(
        ("walsh", rank, mode),
        d,
        sparse.csc_matrix(np.pad(row, ((0, 0), (r.m + r.kt, 0)))),
        0.0,
        eye(d),
        8.0,
        weight=0.00005,
    )


def walsh(A, rank):
    if rank == 16:
        block(A, rank, "residue", [0, 4], 1)
    else:
        block(A, rank, "binary", [0, 2, 4], 1)
        block(A, rank, "residue", [0, 4], 2 ** (16 - rank))
    block(A, rank, "second", [4], 1, 2)
