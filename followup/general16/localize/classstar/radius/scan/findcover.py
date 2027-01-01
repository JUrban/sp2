"""Discover the ten covers. These searches are not required to check them."""

from gridspace import Board
import networkx as nx
import scipy.sparse as sp
from scipy.optimize import linprog
from fractions import Fraction as Q
import numpy as np
from pathlib import Path
import lzma


def colors(M, c):
    Z = M @ sp.csr_matrix((np.ones(len(c), int), (np.arange(len(c)), c)))
    return np.unique(Z.toarray(), axis=0, return_inverse=True)[1]


def lift(M, G):
    # Seek two five-cliques and a point adjacent to both four-cliques.
    n = len(G)
    r = G.sum(1)
    K = np.flatnonzero(M.sum(1).A1 == 5)
    F = M[K].indices.reshape(-1, 5)
    E = np.where((np.sort(r[F], axis=1) == np.array([37, 37, 57, 57, 72])).all(1))[0]
    F = F[E]
    H = np.flatnonzero(r == 75)
    Y = F[np.arange(len(F)), np.argmax(r[F], axis=1)]
    blocks = []
    A = M[K[E]] @ G[:, H].astype(np.int32)
    for j, x in enumerate(H):
        ids = np.flatnonzero(A[:, j] == 4)
        B = G[Y[ids]][:, Y[ids]]
        i, k = np.where(np.triu(B, 1))
        assert not G[Y[ids], x].any()
        if len(i):
            blocks.append(np.column_stack([F[ids[i]], F[ids[k]], np.repeat(x, len(i))]))
    J = np.vstack(blocks)
    J[:, :5] = np.take_along_axis(J[:, :5], np.argsort(r[J[:, :5]], axis=1), axis=1)
    J[:, 5:10] = np.take_along_axis(J[:, 5:10], np.argsort(r[J[:, 5:10]], axis=1), axis=1)
    R = sp.csr_matrix(
        (np.ones(J.size, int), J.flatten(), np.arange(0, J.size + 1, 11)), shape=(len(J), n)
    )
    R.sum_duplicates()
    return sp.vstack([M, R], format="csr"), J


def cover(u, v, X, s):
    G = X @ X.T > 8
    np.fill_diagonal(G, False)
    cl = list(nx.find_cliques(nx.from_numpy_array(G)))
    M = sp.csr_matrix(
        (np.ones(sum(map(len, cl)), int), np.concatenate(cl), np.cumsum([0] + list(map(len, cl)))),
        shape=(len(cl), len(G)),
    )
    if u == 4 and v >= 2:
        M, J = lift(M, G)
    h = np.ones(M.shape[0], int)
    h[len(cl) :] = 2
    z = np.zeros(M.shape[1], int)
    c = colors(M, z)
    for _ in range(10):
        w = colors(M.T, c)
        d = colors(M, w)
        if w.max() == z.max() and c.max() == d.max():
            break
        z, c = w, d
    L = np.unique(c, return_index=True)[1]
    E = M[L] @ sp.csr_matrix((np.ones(len(z), int), (np.arange(len(z)), z)))
    a = linprog(-np.bincount(z), E, h[L])
    assert abs(-a.fun - s.sum()) < 1.0e-6
    y = [
        Q(float(-x)).limit_denominator(100000) / int(deg)
        for x, deg in zip(a.ineqlin.marginals, np.bincount(c))
    ]
    print(
        "types",
        max(z) + 1,
        len(L),
        "positive",
        sum(q > 0 for q in y),
        "lift",
        len(h) - len(cl),
        flush=True,
    )
    file = Path("covers") / f"{u}{v}.xz"
    with lzma.open(file, "wt", preset=3) as out:
        for i, k in enumerate(c):
            if y[k] > 0:
                row = cl[i] if h[i] == 1 else J[i - len(cl)]
                print(y[k].numerator, y[k].denominator, h[i], *row, file=out)


if __name__ == "__main__":
    Path("covers").mkdir(exist_ok=True)
    p = Board()
    for u in range(1, 5):
        for v in range(1, u + 1):
            X, s, _ = p.case(u, v)
            cover(u, v, X, s)
