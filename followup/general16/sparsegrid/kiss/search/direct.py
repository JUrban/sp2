from base import *
from near import U
from group import generators

code = 9 ** np.arange(16)


def contact():
    # 8 displacements per external point
    if not os.path.exists("contact.npz"):
        pos = []
        for a in np.array_split(A, 64):
            i, j = np.where(a.astype(np.float32) @ P.astype(np.float32).T == -4)
            assert len(i) == len(a) * 960
            pos.append(j.reshape(-1, 960))
        v = np.vstack(pos)
        x = A[:, None, :] + P[v]
        assert np.all((x * x).sum(axis=-1) == 16)
        raw = x @ code
        ids, c = np.unique(raw, return_counts=True)
        assert np.all(c == 8) and len(ids) == 518400
        idx = np.searchsorted(ids, raw).astype(np.int32)
        X = np.empty((len(ids), 16), np.int8)
        X[idx] = x
        assert np.all(X[idx] == x)
        assert not np.any(np.isin(A @ code, ids))
        np.savez("contact.npz", v=v.astype(np.int16), idx=idx, X=X)
    d = np.load("contact.npz")
    return d["v"], d["idx"], d["X"]


G = generators()


def stabs(a, k=16):
    rng = np.random.default_rng(9987)
    m = 25000
    t = np.tile(4 * np.eye(16, dtype=np.int16), (m, 1, 1))
    for j in range(43):
        c = rng.integers(0, len(G), m)
        if j == 40:
            c[:] = 4
        if j == 41:
            c[:] = 3
        t = (t @ G[c]) // 4
    x = (a @ t).astype(np.int8)
    key = (x // 4) @ code
    o = np.argsort(key)
    e = np.where(np.diff(key[o]) == 0)[0]
    h = t[o[e]] @ t[o[e + 1]].transpose(0, 2, 1) // 4
    h = h[np.any(h != 4 * np.eye(16), axis=(1, 2))]
    h = np.unique(h, axis=0)
    assert np.all(a @ h == 4 * a)
    return h[rng.permutation(len(h))[:k]]


def orb(a, h):
    from scipy.sparse.csgraph import connected_components

    m = a @ code
    s = m.argsort()
    m = m[s]
    pos = [s[np.searchsorted(m, a @ (x @ code) // 4)] for x in h]
    n = len(m)
    y = sp.coo_matrix(
        (np.ones(n * len(h), dtype=np.int8), (np.tile(np.arange(n), len(h)), np.concatenate(pos))),
        shape=(n, n),
    )
    k, c = connected_components(y, directed=False)
    first = np.unique(c, return_index=True)[1]
    return c, first, np.bincount(c)


v, idx, X = contact()


def setup(a, tag="u"):
    path = "orbit_" + tag + ".npz"
    if not os.path.exists(path):
        h = stabs(a, 8)
        print("sample stabilizer", tag, len(h), flush=True)
        c, p, t = orb(A, h)
        d, q, s = orb(X, h)
        print("orbits", len(t), len(s), flush=True)
        np.savez(path, h=h, c=c, p=p, t=t, d=d, q=q, s=s)
    r = np.load(path)
    return tuple(r[x] for x in ("c", "p", "t", "d", "q", "s"))


if __name__ == "__main__":
    print(v.shape, idx.shape, X.shape)
    for a, tag in [(U, "u"), (X[0], "x"), (A[0], "p")]:
        c, p, t, d, q, s = setup(a, tag)
        print("at", a, "labels", len(t), len(s))
        print((A[p] @ a), t)
        print(np.unique(X[q] @ a, return_counts=True))
