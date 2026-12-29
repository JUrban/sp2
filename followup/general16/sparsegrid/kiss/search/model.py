from modes import *
from direct import idx, v, P
import cvxpy as cp


def caps():
    selected = np.arange(R)[b == 0]
    E = np.zeros((len(selected), R))
    F = np.zeros((len(selected), 16, R))
    for k, j in enumerate(selected):
        r = p[j]
        E[k, j] = 8
        pos = c[i[j], idx[r] + n[0]]
        E[k] += np.bincount(pos, minlength=R)
        E[k, diag[i[j]]] -= 8
        np.add.at(F[k].T, pos, P[v[r]] * 4 + A[r])
    return E, F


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


def capvar(y, dens, mode=1):
    E, F = caps()
    pick = i[b == 0]
    B = cp.multiply(n[pick], E @ y)
    G = []
    if mode >= 1:
        G.append(B <= 0)
    if mode >= 2:
        # Absolute coordinate sum for k<8 by orthogonality
        A = F.reshape(-1, R) * np.repeat(n[pick], 16)[:, None]
        M = sp.csr_matrix(A) @ y
        # can tighten
        lim = 11 * cp.reshape(cp.vstack([B] * 16), (len(pick) * 16,), order="F")
        G.extend([M + lim <= 0, -M + lim <= 0])
    if mode >= 3:
        G.append(E @ y == 0)
    return G


def solve(alpha, mode=0, out=None):
    y, dens, W = setvar()
    mass = np.array([1.0, 1.0, alpha])
    W += capvar(y, dens, mode)
    W.append(dens @ mass == 1)
    cost = mult * mass[i] * mass[b]
    obj = cost @ y
    prob = cp.Problem(cp.Maximize(obj / 4320.0), W)
    val = prob.solve(solver="CLARABEL", tol_gap_abs=1.0e-9, tol_gap_rel=1.0e-9, tol_feas=1.0e-9)
    print("alpha", alpha, "mode", mode, "score", val * 4320, prob.status, dens.value, flush=True)
    if out:
        np.savez(out, c=y.value, val=val)


if __name__ == "__main__":
    for j in [0, 1, 2, 3]:
        solve(1 / 12, j, "m%d" % j)
