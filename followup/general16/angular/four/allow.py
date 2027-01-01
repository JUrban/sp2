"""Numerical reoptimization with geometric inequalities from conditional.py.

A law of tetrahedra supplies the marginals, and each left hand side
is linear in these. Set MAXMARK to 2 or 3. Set HEIGHT to the largest
coefficient to try for axis directions. Zero uses just fixed cells.
"""

import os
from itertools import product
from math import gcd
import numpy as np
from scipy import sparse
from blocks import Array, grids
from search import Test


def add(a, k, height):
    r = a.r
    I = []
    J = []
    data = []
    rows = 0
    lengths = []

    def addrow(x, j, b):
        nonlocal rows
        V = np.array(x)
        p = np.flatnonzero(V)
        I.extend([rows] * (len(p) + 1))
        J.extend([b] + list(j[p]))
        data.extend([float(os.getenv("ROOM", "1"))] + list(-V[p]))
        rows += 1

    d = np.array(
        [p for p in product(range(-height, height + 1), repeat=k) if gcd(*p) == 1]
    ).reshape(-1, k)
    n = r.m
    if k == 2:
        sets = [((i,), np.array([[1, t], [t, 1]]), i) for i, t in enumerate(r.t)]
    else:
        sets = []
        for i, (u, v, w) in enumerate(r.tri.V):
            x, y, z = r.t[[u, v, w]]
            sets.append(((u, v, w), np.array([[1, x, y], [x, 1, z], [y, z, 1]]), n + i))
    cell_count = 0
    for anchor, G, b in sets:
        if k == 2:
            x = np.stack(np.nonzero(r.I[anchor[0]] >= 0), axis=-1)
            t = r.I[anchor[0]][tuple(x.T)]
            Z = 1 / r.cnt[t]
            J0 = n + t
        else:
            g = np.flatnonzero(np.all(r.v[:, :3] == anchor, axis=1))
            x = r.v[g, 3:]
            Z = r.w[g] * r.cnt[b - n]
            J0 = n + r.kt + r.loc[g]
        u = r.t[x]
        C = (a.N - k) * Z
        v = (u @ np.linalg.inv(G) * u).sum(1)
        for i in np.flatnonzero(v > 0.50000001):
            bound = int(1 / (2 * v[i] - 1) + 1.0e-7)
            if bound >= a.N - k:
                continue
            addrow([C[i] / bound], J0[i : i + 1], b)
            cell_count += 1
        if not len(d):
            continue
        charges = np.maximum(
            0, 2 * np.maximum(d @ u.T, 0) ** 2 / np.sum((d @ G) * d, axis=1)[:, None] - 1
        )
        for z in charges:
            if np.count_nonzero(z > 1.0e-10) > 1:
                addrow(np.where(z > 1.0e-10, C * z, 0), J0, b)
    M = sparse.csr_matrix((data, (I, J)), shape=(rows, a.nvar))
    # Keep one representative of numerically identical inequalities.
    M.eliminate_zeros()
    U = {}
    for i, (l, h) in enumerate(zip(M.indptr, M.indptr[1:])):
        U[tuple(M.indices[l:h]), tuple(M.data[l:h].round(9))] = i
    M = M[list(U.values())]
    print(
        "caps",
        k,
        "height",
        height,
        "cells",
        cell_count,
        "rows",
        rows,
        "unique",
        M.shape[0],
        "nonzeros",
        M.nnz,
        flush=True,
    )
    if M.shape[0]:
        a.block(("allow", k), 0, M, 0.0, 0.0, 1.0)


def main():
    import sys

    grid, N, h = map(int, sys.argv[1:4])
    r = Array(grids[grid])
    r.summary()
    a = Test(r, N)
    if h >= 0:
        a.anchored(h)
    for k in range(2, int(os.getenv("MAXMARK", "3")) + 1):
        add(a, k, int(os.getenv("HEIGHT", "2")))
    if os.getenv("EXTRA") is not None:
        from extra import apply

        apply(a, os.environ["EXTRA"])
    if os.getenv("PACK"):
        from custom import Normal

        u = Normal(a)
        u.solve()
    else:
        a.solve()
    a.check()
    if name := os.getenv("SAVE"):
        np.savez(name, t=r.t, q=a.q, N=N, rep=r.rep)


if __name__ == "__main__":
    main()
