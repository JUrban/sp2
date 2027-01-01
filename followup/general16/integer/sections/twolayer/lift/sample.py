"""Exchange frequencies for the displacement support of the whole signed cube."""

import numpy as np
from itertools import combinations_with_replacement
from tor import polynomials, grid
from endpoint import samples
import highspy as hi
import sys, os


def axis(X):
    V, q, C = polynomials(X, 32)
    assert np.all(X[0] == 2) and len(C) == 54
    I = np.r_[np.arange(len(X)), len(X) + np.flatnonzero(X.min(axis=1) > -2)]
    W = V[I] / V[0]
    return W, q, C, I


def find(X, qmax, limit=120, add=48, wd="test", eps=1.0e-9):
    if isinstance(X, tuple):
        L, q, C, I, X = X
    else:
        L, q, C, I = axis(X)
    a, b = np.triu_indices(len(C))
    weights = q[a] + q[b]
    ind = np.argsort(weights, kind="stable")
    ind = ind[weights[ind] <= qmax]
    a, b = a[ind], b[ind]
    n = len(a)
    h = hi.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("solver", "simplex")
    h.setOptionValue("simplex_strategy", 4)
    h.setOptionValue("primal_feasibility_tolerance", eps)
    h.setOptionValue("dual_feasibility_tolerance", eps)
    lo = np.zeros(n)
    lo[0] = 16.0
    up = lo.copy()
    up[8:] = hi.kHighsInf
    h.addRows(n, lo, up, 0, [], [], [])
    if os.getenv("GRAD"):
        corners = np.where((abs(X[I % len(X)]) == 2).all(axis=1))[0]
        J = np.array([1.0 - i / 2 if j == -1 else 0.0 for i, j in C])
        for c0 in map(int, os.getenv("GRAD").split(",")):
            K = L[corners[c0]]
            row = (J[a] * K[b] + J[b] * K[a]) * 8
            m = np.flatnonzero(row)
            h.addCol(0.0, -hi.kHighsInf, hi.kHighsInf, len(m), m, row[m])
    done = []

    def include(p, r):
        H = 8.0 * (L[p[:, None], a] * L[r[:, None], b] + L[p[:, None], b] * L[r[:, None], a])
        for i, j, row in zip(p, r, H):
            assert (i, j) not in done
            z = np.where(abs(row) > 1.0e-11)[0]
            h.addCol(-64.0 if i == j == 0 else 0.0, 0.0, hi.kHighsInf, len(z), z, row[z])
            done.append((i, j))

    starts = np.where((abs(X[I % len(X)]) == 2).all(axis=1))[0]
    print("start", n, len(starts), L.shape, flush=True)
    i, j = np.triu_indices(len(starts))
    include(starts[i], starts[j])
    N = len(L)
    for it in range(limit):
        h.run()
        assert h.getModelStatus() == hi.HighsModelStatus.kOptimal, h.getModelStatus()
        v = h.getSolution()
        cols = v.col_value[-len(done) :]
        M = np.zeros((len(C), len(C)))
        M[a, b] = -16 * np.array(v.row_dual)
        Z = (L @ ((M + M.T) * 0.5)) @ L.T
        Z[0, 0] -= 64
        for i0 in range(N):
            Z[i0, :i0] = np.inf
        d, e = np.array(done).T
        Z[d, e] = np.inf
        print(
            it,
            len(done),
            h.getInfo().simplex_iteration_count,
            cols[0] * 64,
            np.min(v.row_value[8:]),
            np.min(Z),
            np.count_nonzero(Z < -1.0e-8),
            flush=True,
        )
        nz = np.flatnonzero(np.array(cols) > 1.0e-11)
        np.savez(
            wd,
            pos=np.array(done)[nz],
            p=np.array(cols)[nz],
            extra=np.array(v.col_value[: -len(done)]),
            multipliers=np.array(v.row_dual),
            X=X,
        )
        m = Z.min(axis=1)
        ix0 = np.argsort(m)[:add]
        ix = ix0 * N + np.argmin(Z[ix0], axis=1)
        ix = ix[Z.ravel()[ix] < -1.0e-8]
        if len(ix) == 0:
            break
        include(ix // N, ix % N)
    return h


if __name__ == "__main__":
    kind, n, Q = sys.argv[1:4]
    X = (samples if kind == "s" else grid)(int(n))
    if kind == "s":
        X = X[::-1].copy()
    find(X, int(Q), wd=os.getenv("WD", "test"))
