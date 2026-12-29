from g import *
from scipy.sparse.csgraph import connected_components
from scipy.sparse import coo_matrix
from scipy.linalg import block_diag


def index(u):
    return np.ascontiguousarray(u.astype("i1")).view("V16").ravel()


V = index(q)
ix = V.argsort()
vk = V[ix]


def perm(w):
    z = index(w)
    g = ix[vk.searchsorted(z)]
    assert np.array_equal(q[g], w)
    return g


def generators():
    # e dot f Hadamard, order by gl4
    A = (e @ f.T) // 2
    bi = []
    for i in range(1, 16):
        if not bi or np.linalg.matrix_rank((1 - A[bi + [i]]) * 0.5) > len(bi):
            vi = np.unique(A[bi + [i]].T, axis=0)
            if len(vi) > 1 << len(bi):
                bi.append(i)
                if len(bi) == 4:
                    break
    F = f[np.argsort((1 - A[bi]).T @ 2 ** np.arange(4) // 2)]
    H = np.array([[(-1) ** ((i & j).bit_count()) for i in range(16)] for j in range(16)])
    M = e @ F.T // 2
    E = e[[np.where((M == w).all(axis=1))[0][0] for w in H]]
    assert np.array_equal(E @ F.T // 2, H)
    for B in [
        E[[j ^ (2 * (j & 1)) for j in range(16)]],
        E[[((j * 2) % 16) + (j // 8) for j in range(16)]],
        F,
    ]:
        yield perm(q @ E.T @ B // 8)
    yield perm(h - q)


def orbits(W):
    n = len(q)
    L = coo_matrix(
        (np.ones(W.size, np.int8), (np.tile(np.arange(n), len(W)), W.ravel())), shape=(n, n)
    )
    return connected_components(L, directed=False)[1]


def main():
    G = np.stack(list(generators()))
    types = orbits(G)
    roots = np.unique(types, return_index=True)[1]
    print("type", roots, np.bincount(types), flush=True)
    assert len(roots) == 4
    N = len(q)
    T = np.empty((N, N), np.int16)
    T[roots] = np.arange(N)
    reached = types * 0
    z = list(roots)
    reached[z] = 1
    for j in z:
        for m in range(4):
            k = G[m, j]
            if reached[k]:
                continue
            T[k] = G[m, T[j]]
            z.append(k)
            reached[k] = 1
    assert reached.all()
    INV = np.argsort(T, axis=1).astype(np.int16)
    rng = np.random.default_rng(42)
    vs = []
    off = [0]
    c = []
    for a in range(4):
        j = rng.choice(np.flatnonzero(types == a), size=64)
        m = rng.integers(0, 4, len(j))
        stab = INV[G[m, j][:, None], G[m[:, None], T[j]]]
        g = orbits(stab)
        print(a, len(np.unique(g)), np.bincount(g)[:18])
        vs.append(np.unique(g, return_index=True)[1])
        c.append(g + off[-1])
        off.append(off[-1] + len(vs[-1]))
    c = np.array(c)
    off = np.array(off)
    p = np.concatenate(vs)
    n = np.bincount(types)
    b = types[p]
    i = np.repeat(np.arange(4), np.diff(off))
    adj = c[b, INV[p, roots[i]]]
    s = np.bincount(c.ravel())
    diag = c[np.arange(4), roots]
    assert np.all(adj[adj] == np.arange(len(adj)))
    V = q[roots]
    Z = q
    np.savez(
        "act.npz",
        i=i,
        b=b,
        s=s,
        adj=adj,
        n=n,
        c=c,
        off=off,
        p=p,
        V=V,
        Z=Z,
        diag=diag,
        types=types,
        roots=roots,
    )
    invg = INV[p]
    np.save("invg.npy", invg)
    print("params", len(adj), diag, off, flush=True)
    with open("table.bin", "wb") as file:
        for j in range(len(p)):
            x = c[i[j]] - off[i[j]]
            y = c[b[j], invg[j]] - off[b[j]]
            r = np.diff(off)
            tbl = np.zeros((r[i[j]], r[b[j]]), np.int32)
            np.add.at(tbl, (x, y), 1)
            tbl.tofile(file)


if __name__ == "__main__":
    main()
