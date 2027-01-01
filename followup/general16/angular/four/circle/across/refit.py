"""Numerical refit of the antipodal table under cross-center and cap cuts."""

from lines import Lines, Model, grids, full, signed
from axis import solve
from lmark import attach
from os import getenv
from pathlib import Path
import numpy as np, sys, json
from scipy import sparse
from itertools import permutations, product, combinations

bad = [(-1, -1, 4, -4, -4, 2), (-1, -1, 4, -4, -2, 4)]


def unlabel(V, t):
    return np.rint(signed(V, t) * 8).astype(int)


def remove(r):
    nbad = int(getenv("REMOVE", "2"))
    T = [tuple(row) for row in unlabel(r.rep, r.t)]
    idx = [i for i, t in enumerate(T) if t not in bad[:nbad]]
    assert len(idx) + nbad == r.kq
    r.rep = r.rep[idx]
    r.kq = len(r.rep)
    r.L = r.L[:, idx]
    assert np.min(r.L.sum(axis=1)) > 0


def cases(r):
    V = unlabel(r.rep, r.t)
    S = np.tile(np.eye(4, dtype=int) * 8, (len(V), 1, 1))
    for k, (i, j) in enumerate([(i, j) for i in range(4) for j in range(i)]):
        S[:, i, j] = S[:, j, i] = V[:, k]
    oracle = {}
    for i, j, k, l in permutations(range(4)):
        for y, z in product((-1, 1), repeat=2):
            a, b, c = S[:, i, j] * y, S[:, i, k] * z, S[:, j, k] * y * z
            for u in np.flatnonzero((a >= b) & (b >= abs(c))):
                T = tuple(map(int, (a[u], b[u], c[u])))
                v = tuple(map(int, (S[u, i, l], S[u, j, l] * y, S[u, k, l] * z)))
                v = max(v, tuple(-x for x in v))
                oracle.setdefault(T, {}).setdefault(v, []).append(u)
    out = {}
    for T, G in oracle.items():
        L = list(G)
        A = np.zeros((len(L), r.kq))
        for i, k in enumerate(L):
            np.add.at(A[i], G[k], 1.0)
        s = A.sum(axis=0).max()
        out[T] = (np.array(L), A / s)
    return out


def caps(A):
    r = A.r
    I = []
    for T, (L, M) in cases(r).items():
        x, y, z = L.T
        for t, (i, j) in zip(T, [(0, 1), (0, 2), (1, 2)]):
            if abs(t) != 1:
                continue
            u, v = L[:, i], L[:, j] * np.sign(t)
            q = np.minimum(abs(u), abs(v)) == 4
            J = q & (u * v < 0)
            if np.any(J):
                # If the third mark lies on the selected side of the cap
                # (possibly with its opposite sign), subtract its contribution.
                h = 7 - int(abs(T[0]) + abs(T[1]) + abs(T[2]) == 9 and np.prod(T) < 0)
                I.append(M.sum(axis=0) * h - (A.N - 3) * M[J].sum(axis=0))
        if T == (4, 4, -2):
            J = (np.abs(y - z) == 2) & (x == 2) & (y + z == 6)
            K = (np.abs(y - z) == 3) & (x == 1) & (y + z == 5)
            I.append(M.sum(axis=0) * 32 - (A.N - 3) * (4 * M[J].sum(axis=0) + M[K].sum(axis=0)))
    I = np.unique(I, axis=0)
    print("added", len(I), "cuts", flush=True)
    A.block(
        ("caps",),
        0,
        sparse.csc_matrix(np.pad(I, ((0, 0), (r.m + r.kt, 0)))),
        0.0,
        1.0,
        0.04,
        weight=1 / 10.0,
    )


def main():
    N, D, mark = map(int, sys.argv[1:4])
    r = Lines(grids[54])
    remove(r)
    A = Model(r, N)
    attach(A, mark)
    if not getenv("NOCAP"):
        caps(A)
    if getenv("WALSH"):
        from binary import walsh
        walsh(A, int(getenv("WALSH")))
    full(A, D)
    solve(A)


if __name__ == "__main__":
    main()
