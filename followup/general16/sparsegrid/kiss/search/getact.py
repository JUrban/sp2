from large import *
from scipy.sparse.csgraph import breadth_first_order
import scipy.sparse as sp


def prepare():
    data = [np.load(f"lg{i}.npz") for i in range(3)]
    p = np.concatenate([d["p"] for d in data])
    D = np.array([len(d["p"]) for d in data])
    off = np.r_[0, np.cumsum(D)]
    i = np.repeat(np.arange(3, dtype=np.int32), D)
    b = np.searchsorted(start[1:], p + 1)
    c = np.vstack([d["c"] + off[j] for j, d in enumerate(data)]).astype(np.int32)
    key = Z @ code
    t = np.argsort(key)
    k = key[t]
    assert np.all(np.diff(k) > 0)
    M = np.stack([t[np.searchsorted(k, Z @ (g @ code) // 4)] for g in G], axis=1).astype(np.int32)
    print("permutations", M.shape, flush=True)
    m = sp.csr_matrix(
        (np.ones(M.size, dtype=np.int8), M.ravel(), np.arange(N + 1) * len(G)), shape=(N, N)
    )
    pred = np.full(N, -1, np.int32)
    for j in range(3):
        q, prev = breadth_first_order(m, base[j])
        assert len(q) == n[j]
        pred[q] = prev[q]
        print(j, len(q), flush=True)
    T = []
    adj = []
    for r, a in enumerate(p):
        F = np.eye(16, dtype=np.int64) * 4
        z = a
        while z != base[b[r]]:
            h = pred[z]
            assert h >= 0
            e = np.where(M[h] == z)[0][0]
            F = F @ G[e].T // 4
            z = h
        assert np.all(Z[a] @ F == 4 * V[b[r]])
        T.append(F)
        u = V[i[r]] @ F @ code // 4
        adj.append(c[b[r], t[np.searchsorted(k, u)]])
    L = len(p)
    adj = np.array(adj)
    assert np.all(adj[adj] == np.arange(L))
    s = np.concatenate([d["s"] for d in data])
    assert np.all((s * n[i])[adj] == s * n[i])
    diag = c[np.arange(3), base]
    T = np.array(T)
    np.savez("act.npz", p=p, i=i, b=b, c=c, s=s, adj=adj, diag=diag, T=T.astype(np.int8), off=off)
    with open("act.bin", "wb") as f:
        np.r_[N, D, L].astype(np.int32).tofile(f)
        for u in (Z, key, c, i, b, T @ code):
            print(u.shape, u.dtype, flush=True)
            u.tofile(f)


if __name__ == "__main__":
    prepare()
