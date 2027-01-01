"""Fractional upper via color refinement of the incidence graph."""

import numpy as np
from collections import Counter
import networkx as nx
import scipy.sparse as sp
from scipy.optimize import linprog
from pathlib import Path
import sys


def matrix(U):
    A = U @ U.T > 8
    np.fill_diagonal(A, False)
    c = list(nx.find_cliques(nx.from_numpy_array(A)))
    return sp.csr_matrix(
        (np.ones(sum(map(len, c)), int), np.concatenate(c), np.cumsum([0] + list(map(len, c)))),
        shape=(len(c), len(U)),
    )


def colors(M, c):
    Z = M @ sp.csr_matrix((np.ones(len(c), int), (np.arange(len(c)), c)))
    return np.unique(Z.toarray(), axis=0, return_inverse=True)[1]


def bound(U):
    M = matrix(U)
    v = np.zeros(len(U), int)
    c = colors(M, v)
    for i in range(10):
        w = colors(M.T, c)
        d = colors(M, w)
        if w.max() == v.max() and c.max() == d.max():
            break
        v, c = w, d
    I, J = np.unique(v, return_index=True)[1], np.unique(c, return_index=True)[1]
    E = (M[J] @ sp.csr_matrix((np.ones(len(v), int), (np.arange(len(v)), v)))).toarray()
    b = np.bincount(v)
    r = linprog(-b, E, np.ones(len(E)), method="highs")
    y = -r.ineqlin.marginals[np.array(c)] / np.bincount(c)[c]
    assert (M.T @ y >= 1 - 1.0e-6).all()
    print(
        M.shape,
        len(v),
        len(I),
        len(J),
        -r.fun,
        np.round(y.sum(), 5),
        np.round((M.T @ y).min(), 6),
        flush=True,
    )


if __name__ == "__main__":
    for f in sorted(Path(sys.argv[1]).glob("u??.npy")):
        print(f.stem, end=" ", flush=True)
        bound(np.load(f))
