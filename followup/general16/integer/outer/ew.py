"""Small numerical test on all four innermost shells of one E8."""

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


def e8():
    g = 2 * np.eye(8, dtype=np.int32)
    for i, j in [(0, 1), (0, 2), (2, 3), (0, 4), (4, 5), (5, 6), (6, 7)]:
        g[i, j] = g[j, i] = -1
    e = np.eye(8, dtype=np.int32)
    vertices = []
    pred = []
    shell = []
    index = {}
    reps = []
    for q, start in enumerate([e[0] * 0, e[0], e[1] + e[2], e[1] + e[2] + e[4]]):
        reps.append(len(vertices))
        work = [start]
        index[start.tobytes()] = len(vertices)
        pred.append((-1, -1))
        for x in work:
            u = len(vertices)
            assert index[x.tobytes()] == u
            vertices.append(x)
            shell.append(q)
            for i, t in enumerate(g @ x):
                if t:
                    y = x.copy()
                    y[i] -= t
                    if y.tobytes() not in index:
                        index[y.tobytes()] = len(index)
                        work.append(y)
                        pred.append((u, i))
    v = np.stack(vertices)
    shell = np.array(shell)
    n = len(vertices)
    assert np.array_equal(np.bincount(shell), [1, 240, 2160, 6720])

    def reflect(a):
        dst = v - np.outer(v @ (g @ a), a)
        return np.array([index[b.tobytes()] for b in dst])

    roots = np.array([a for a in v[shell == 1] if a[np.flatnonzero(a)[0]] > 0])
    ref = np.stack([reflect(a) for a in roots])
    simple = np.stack([reflect(a) for a in e])
    H = np.zeros((n, n), dtype=np.int16)
    rep = []
    for i in reps:
        fixed = ref[roots @ (g @ v[i]) == 0]
        source = np.tile(np.arange(n), len(fixed))
        G = coo_matrix((np.ones(len(source)), (source, fixed.ravel())), shape=(n, n))
        no, row = connected_components(G, directed=False)
        H[i] = row + len(rep)
        rep.extend((i, j) for j in np.unique(row, return_index=True)[1])
    for u, (x, i) in enumerate(pred):
        if i >= 0:
            H[u] = H[x, simple[i]]
    rep = np.array(rep)
    a, b = rep.T
    trans = H[b, a]
    N = np.bincount(H.ravel())
    assert np.array_equal(trans[trans], np.arange(len(rep)))
    assert np.array_equal(N, N[trans])
    assert np.array_equal(np.unique(H.diagonal()), H[reps, reps])
    t = ((v[a] @ g) * v[b]).sum(axis=1)
    Q = np.array([shell[a], shell[b], t])
    print("orbitals", len(rep))
    for j in range(4):
        for k in range(j, 4):
            print(j, k, sorted(t[(shell[a] == j) & (shell[b] == k)].tolist()))
    return H, rep, N, trans, Q, v, g


def mul(H, rep, N):
    n = len(N)
    p = []
    for k, (a, b) in enumerate(rep):
        vals, c = np.unique(H[a].astype("i") * n + H[:, b], return_counts=True)
        p.append(np.array([vals // n, vals % n, 0 * vals + k, c]))
    i, j, k, c = np.concatenate(p, axis=1)
    w = np.sqrt(N)
    c = c * w[k] / (w[i] * w[j])
    return i, j, k, c


def blocks(H, rep, N, trans, Q, seed=16):
    n = len(N)
    i, j, k, c = mul(H, rep, N)
    a = np.random.default_rng(seed).normal(size=n)
    a = a + a[trans]
    A = np.bincount(k * n + i, weights=c * a[j], minlength=n * n).reshape(n, n)
    assert np.max(abs(A - A.T)) < 1e-10
    vec = []
    val = []
    for t in np.unique(Q[0]):
        ids = np.where(Q[0] == t)[0]
        W, V = np.linalg.eigh(A[np.ix_(ids, ids)])
        val.extend(W)
        u = np.zeros((len(ids), n))
        u[:, ids] = V.T
        vec.extend(u)
    v = np.argsort(val)
    val = np.array(val)[v]
    vec = np.array(vec)[v]
    assert np.max(abs(A @ vec.T - vec.T * val)) < 1e-10
    split = np.where(np.diff(val) > 1e-9)[0] + 1
    P = np.zeros((n, n))
    B = []
    for U in sorted(np.split(vec, split), key=len, reverse=True):
        row = np.bincount(i, weights=U[0, k] * U[0, j] * c, minlength=n)
        if np.linalg.norm(P @ row) > np.linalg.norm(row) * 0.9:
            continue
        L = np.array([np.bincount(i, weights=x[k] * y[j] * c, minlength=n) for x in U for y in U])
        f = 1 / np.dot(row, row)
        assert abs(f - round(f)) < 1e-6, f
        d = len(U)
        assert np.max(abs(round(f) * (L @ L.T) - np.eye(d * d))) < 1e-7
        assert np.max(abs(L @ P)) < 1e-7
        P += round(f) * (L.T @ L)
        tags = Q[0, np.argmax(abs(U), axis=1)]
        print("degree", round(f), "shells", tags)
        B.append((round(f), tags, L.reshape(d, d, n)))
    assert np.max(abs(P - np.eye(n))) < 1e-6
    return B


if __name__ == "__main__":
    H, rep, N, trans, Q, v, g = e8()
    B = blocks(H, rep, N, trans, Q)
    assert sum(len(t) * f for f, t, L in B) == len(v)
