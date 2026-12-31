"""LP postprocessing for the search. A positive residual is inconclusive."""

from move import *
from scipy.optimize import linprog


def pair():
    C, N, R, S, L = read()
    Q, I = np.unique(L[:, 0], return_inverse=True)
    F = np.eye(len(Q), dtype="i")[I]
    for j in range(12):
        A = F.reshape(-1, 2, 2**j, len(Q))
        u, v = A[:, 0].copy(), A[:, 1].copy()
        A[:, 0] = u + v
        A[:, 1] = u - v
    P = np.unique(F, axis=0)[::-1]
    assert len(P) == len(Q)
    a, b = np.tril_indices(len(Q))
    A = P[a[:, None], a] * P[b[:, None], b] + P[a[:, None], b] * P[b[:, None], a] * (a != b)
    return A


def raw(s, fn):
    r = np.load(fn)
    g = float(r["g"])
    V = r["V"]
    step = float(r["step"])
    D = Move(s, g)
    D.x[:] = r["x"]
    U = D.affine(V, step)
    Z = D.project(2 * U - V)
    Q = Z - (2 * U - V)
    print("value", D.x @ s.cnt, "odd", D.x @ (s.cnt * (s.cost % 2)), "error", np.linalg.norm(Z - U))
    u, v = D.bw(Q) * D.iw / step
    d = u * D.g - v
    C = np.bincount(D.pair, weights=D.sq * v, minlength=s.n) + np.bincount(
        D.diag, weights=d[D.kx], minlength=s.n
    )
    z = np.bincount(D.ix, weights=d[D.idx], minlength=s.no) / D.norb
    return C, z


def dual(s, C, z, M=4096):
    J = pair()
    assert np.all(J[0] == s.cnt)
    J = J[1:] / s.cnt
    mi = s.isok
    idx = s.index[s.active]
    v0 = (np.cumsum(mi) - 1)[s.T[idx]]
    # identical pair profiles can be merged by maximizing z
    K, ids = np.unique(np.sort(v0, axis=1), axis=0, return_inverse=True)
    W = np.full(len(K), -np.inf)
    np.maximum.at(W, ids, z[s.active])
    mat = sparse.csr_matrix(
        (np.ones(K.size) / 3, (K.ravel(), np.repeat(np.arange(len(K)), 3))), shape=(sum(mi), len(K))
    )
    E = sparse.vstack(
        [sparse.hstack([sparse.eye(sum(mi)), -mat]), np.r_[np.ones(sum(mi)), np.zeros(len(K))]]
    )
    G = sparse.hstack([sparse.csr_matrix(J[:, mi]), sparse.csr_matrix((len(J), len(K)))])
    obj = np.r_[C[mi], (M - 2) * W]
    opt = linprog(-obj, -G, np.ones(len(J)), E, np.r_[np.zeros(sum(mi)), M - 1], method="highs-ds")
    print(
        "bound on 0",
        C[0] - opt.fun,
        "odd",
        opt.x[: sum(mi)] @ (s.cost[mi] % 2),
        "raw at obj",
        C[0],
        flush=True,
    )


if __name__ == "__main__":
    s = Sym()
    for fn in sys.argv[1:]:
        C, z = raw(s, fn + ".npz")
        dual(s, C, z)
