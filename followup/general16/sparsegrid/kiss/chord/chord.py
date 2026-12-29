from modes import *
import cvxpy as cp


def entries():
    lo = np.minimum(adj, np.arange(R))
    ok = (sq >= 4) | (sq == 0)
    mask = np.flatnonzero(ok & (lo == np.arange(R)))
    w = sp.coo_matrix(
        (1 / np.sqrt(mult[ok]), (np.where(ok)[0], np.searchsorted(mask, lo[ok]))),
        shape=(R, len(mask)),
    ).tocsr()
    return w


def relation():
    d = np.load("mat.npz")
    for j in range(len(d.files) // 2):
        T = d[f"U{j}"]
        L = d[f"L{j}"]
        yield T, L


def setvar(scale=1):
    w = entries()
    x = cp.Variable(w.shape[1], nonneg=True)
    y = w @ x
    dens = cp.multiply(n, y[diag])
    W = []
    for T, L in relation():
        dim = len(L)
        A = T * (np.sqrt(n[i] * n[b])[None, None, :])
        V = sp.csr_matrix(A.reshape(dim * dim, -1)) @ w
        V.data[abs(V.data) < 1.0e-10] = 0
        V.eliminate_zeros()
        W.append(cp.reshape(V @ x, (dim, dim), order="C") >> 0)
    W.append(cp.multiply(n[i], y - y[diag[i]]) <= 0)
    return y, dens, W
