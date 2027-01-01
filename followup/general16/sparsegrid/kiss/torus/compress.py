"""Numerical compression by invariant cyclic subspaces."""

from cells import np, sys
from scipy.sparse.csgraph import connected_components
from scipy import sparse as sp


def components(B, seed=5):
    m = len(B)
    sizes = B[:, :, 0].diagonal()
    assert np.all(sizes > 0)
    A = B.astype(float).transpose(2, 0, 1) / np.sqrt(np.outer(sizes, sizes))
    rng = np.random.default_rng(seed)
    norm = np.linalg.norm(A, axis=(1, 2))
    t = rng.standard_normal((3, len(A))) / np.where(norm == 0, 1, norm)
    X, Y, Z = (t @ A.reshape(len(A), -1)).reshape(3, m, m)
    e, Q = np.linalg.eigh(X)
    K = Q.T @ Y @ Q
    tau = 5.0e-9
    graph = (np.abs(K) > tau) | (np.abs(e[:, None] - e) < 1.0e-10)
    n, c = connected_components(sp.csr_matrix(graph), directed=False)
    for k in range(n):
        S = np.nonzero(c == k)[0]
        u = e[S]
        g = Q[:, S]
        p = np.flatnonzero(np.r_[True, np.diff(u) > 1.0e-10])
        z = np.diff(np.r_[p, len(S)])
        if len(set(z)) > 1 or z[0] == 1:
            W = g
        else:
            h = g.T @ Y @ g[:, 0]
            V = []
            for l, r in zip(p, z):
                w = g[:, l : l + r] @ h[l : l + r]
                assert np.linalg.norm(w) > 1.0e-12
                V.append(w / np.linalg.norm(w))
            W = np.stack(V, axis=1)
        err = np.linalg.norm(Z @ W - W @ (W.T @ Z @ W))
        if err > 1.0e-6:
            print("warning", len(S), z, err)
            W = g
        d = W.shape[1]
        yield e[S[0]], W / np.sqrt(sizes)[:, None], W.T @ A @ W


def compress(path):
    f = np.load(path)
    data = {"V": f["V"], "names": f["names"]}
    used = {}
    for key in f.files:
        if key in data:
            continue
        B = f[key]
        have = used.setdefault(key[0], [])
        ds = []
        ns = []
        for i, (tag, w, a) in enumerate(components(B)):
            ds.append(w.shape[1])
            if any(abs(tag - j) < 1e-8 for j in have):
                continue
            k = key + "_" + str(i)
            data[k] = a
            data["Q" + k] = w
            ns.append(w.shape[1])
            have.append(tag)
        print(
            key, len(B), len(ds), max(ds), len(ns), sum(x * x for x in ns), flush=True
        )
    np.savez("sub" + path, **data)


if __name__ == "__main__":
    compress(sys.argv[1])
