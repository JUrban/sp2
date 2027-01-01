"""Numerical upper screens for a rooted vertical neighborhood."""

from quot import *
import ew
from triangle import gegen
import cvxpy as cp
from scipy import sparse
import contextlib
import io


def solve(index, d=3, export=None):
    V, P, T, B, Q = calc(index)
    n = len(V)
    # Frequencies of orbits of ordered horizontal pairs.
    ix, N = np.unique(B, return_index=True, return_counts=True)[1:]
    rep = np.array(divmod(ix, n)).T
    i, j = rep.T
    sides = Q[i, j]
    trans = B[j, i]
    tags = T[i]
    with contextlib.redirect_stdout(io.StringIO()):
        blocks = ew.blocks(B, rep, N, trans, np.array([tags]))
    # d=3 projects the 56 roots hitting one root positively along it. d=4 uses all roots.
    harmonic = gegen(d + 4, 1 - 2 * np.arange(d + 1) / d, d)
    allowed = (sides[:, None] + np.arange(d + 1)[None, :] >= 4) | (
        (sides[:, None] == 0) & (np.arange(d + 1)[None, :] == 0)
    )
    a, b = np.where(allowed)
    keys = (d + 1) * np.minimum(a, trans[a]) + b
    u, rev = np.unique(keys, return_inverse=True)
    M = sparse.csr_matrix((np.ones(len(rev)), (np.arange(len(rev)), rev)), shape=(len(rev), len(u)))
    X = cp.Variable(len(u), nonneg=True)
    Y = M @ X
    C = [cp.sum(Y[(sides[a] == 0) & (b == 0)]) == 1]
    for f, ts, L in blocks:
        m = len(ts)
        A = L.reshape(m * m, len(N))[:, a] / np.sqrt(N[a])
        A[abs(A) < 1e-10] = 0
        for row in harmonic:
            F = sparse.csr_matrix(A * row[b]) @ M
            C.append(cp.reshape(F @ X, (m, m), order="C") >> 0)
    W = cp.Problem(cp.Maximize(cp.sum(Y)), C)
    value = W.solve(solver="CLARABEL")
    if export is not None:
        export(index, V, B, Q, harmonic, N, rep, blocks, C)
    print(
        "case",
        index,
        d,
        len(u),
        len(C),
        W.status,
        round(value, 7),
        "vs",
        (12 if d == 3 else 48) if index < 11 else (8 if d == 3 else 32),
        np.round(np.bincount(b, weights=Y.value), 4),
        flush=True,
    )


if __name__ == "__main__":
    import sys

    for i in map(int, sys.argv[1:]):
        for d in [3, 4]:
            solve(i, d)
