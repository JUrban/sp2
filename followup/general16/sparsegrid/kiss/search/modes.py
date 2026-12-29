from large import *
from scipy.sparse.csgraph import connected_components
import scipy.sparse as sp

for k, z in np.load("act.npz").items():
    globals()[k] = z
R = len(p)
dot = (V[i] * Z[p]).sum(axis=1)
sq = ((V[i] - Z[p]) ** 2).sum(axis=1) // 4
mult = n[i] * s
assert np.all(sq[adj] == sq)


def obs():
    L = 0
    d = np.memmap("table.bin", mode="r", dtype=np.int32)
    for r in range(R):
        u = slice(off[i[r]], off[i[r] + 1])
        v = slice(off[b[r]], off[b[r] + 1])
        a = d[L : L + len(p[u]) * len(p[v])].reshape(len(p[u]), len(p[v]))
        assert np.all(a.sum(axis=0) == s[v]) and np.all(a.sum(axis=1) == s[u])
        L += a.size
        yield r, u, v, a


def compute():
    rng = np.random.default_rng(42)
    h = rng.normal(size=(R, 3))
    h = (h + h[adj]) / np.sqrt(mult[:, None])
    h[:, 0] *= i == b
    A = np.zeros((R, R, 3))
    for r, u, v, a in obs():
        A[r, u] = (a @ h[v]) * np.sqrt(s[r] / s[u])[:, None]
    assert np.max(abs(A - A.transpose(1, 0, 2))) < 1.0e-10
    F, G, H = A.transpose(2, 0, 1)
    E = np.zeros(R)
    T = np.zeros((R, R))
    for j in range(3):
        for k in range(3):
            idx = np.where((i == j) & (b == k))[0]
            E[idx], T[np.ix_(idx, idx)] = np.linalg.eigh(F[np.ix_(idx, idx)])
    e, ix, ic, ct = np.unique(
        E.round(9), return_index=True, return_inverse=True, return_counts=True
    )
    M = T.T @ G @ T
    edges = (abs(M) > 1.0e-9) | (ic[:, None] == ic)
    d, g = connected_components(sp.csr_matrix(edges), directed=False)
    print("eigenvalues", len(e), "modes", d, flush=True)
    blocks = []
    for j in range(d):
        group = np.flatnonzero(g == j)
        pairs = np.unique(ic[group])
        o = group[0]
        D = len(pairs)
        V0 = np.zeros((R, D))
        for t, k in enumerate(pairs):
            ids = np.flatnonzero(ic == k)
            assert len(ids) == ct[k]
            w = T[:, o] if k == ic[o] else T[:, ids] @ M[ids, o]
            assert np.linalg.norm(w) > 1.0e-10
            V0[:, t] = w / np.linalg.norm(w)
        X0 = H @ V0
        err = np.linalg.norm(X0 - V0 @ (V0.T @ X0)) / np.linalg.norm(X0)
        print(
            j,
            len(group),
            D,
            list(map(int, ct[pairs][:3])),
            round(err, 12),
            b[ix[pairs]],
            flush=True,
        )
        assert err < 1.0e-6
        blocks.append((V0, b[ix[pairs]]))
    print("total", sum(len(u) ** 2 for v, u in blocks), R)
    M = np.zeros((R, R, R), np.float64) if False else None
    # Compute action only on nonzero support
    B = [np.zeros((len(label), len(label), R)) for T, label in blocks]
    C = np.hstack([T for T, label in blocks])
    offsets = np.r_[0, np.cumsum([len(label) for T, label in blocks])]
    for r, u, v, a in obs():
        if np.max(abs(C[r])) < 1.0e-14:
            continue
        DD = (C[u] * np.sqrt(s[r] / s[u])[:, None]).T @ a
        for t, (T, y) in enumerate(blocks):
            if np.max(abs(T[r])) > 1.0e-14:
                B[t][:, :, v] += T[r, :, None, None] * DD[None, offsets[t] : offsets[t + 1]]
    data = {}
    for t, ((T, y), U) in enumerate(zip(blocks, B)):
        err = np.max(abs(U - U.transpose(1, 0, 2)[:, :, adj]))
        print(
            "block",
            t,
            "dim",
            U.shape[0],
            "err",
            err,
            "id",
            np.max(abs(U[:, :, diag].sum(axis=2) - np.eye(len(y)))),
            flush=True,
        )
        U = 0.5 * (U + U.transpose(1, 0, 2)[:, :, adj])
        data[f"U{t}"] = U
        data[f"L{t}"] = y
    np.savez("mat.npz", **data)


if __name__ == "__main__":
    compute()
