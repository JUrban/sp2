"""Symmetry in horizontal distance graphs of index three or four."""

from binary import *
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from functools import lru_cache


@lru_cache(None)
def kinds():
    g, V = shells(3)
    binary = [f for s, t, f in groups(g)]
    cyclic = [a for a, t in reps(g, 4)]
    return g, V, binary + cyclic + [a for a, t in reps(g, 3)]


def acts(i):
    g, V, k = kinds()
    a = k[i]
    h = 4 if i < 11 else 3
    if i < 4:
        val, rows = graph2(V, a)
        f = a.T
        q = 2
        w = np.array([1, 2])
    else:
        val, rows = graph(V, a, h)
        f = a[:, None]
        q = h
        w = np.array([1])
    steps = np.eye(8, dtype="i")
    trans = [None] * h
    for v in product(range(q), repeat=8):
        if all(x is not None for x in trans):
            break
        d = (np.array(v) @ f % q) @ w
        if trans[d] is None:
            trans[d] = np.array(v)
    tr = np.stack(trans)
    bits = np.arange(256)[:, None] >> np.arange(8) & 1
    rx = (bits[None, :] + 2 * tr[:, None]).reshape(-1, 8)

    def fold(x):
        return (x % 2) @ (1 << np.arange(8)) + 256 * ((x // 2 @ f % q) @ w)

    assert np.array_equal(fold(rx), np.arange(256 * h))
    perms = [fold(-rx)]
    roots = V[1][np.all(V[1] @ f % q == 0, axis=1)]
    for v in roots:
        if v[np.nonzero(v)[0][0]] > 0:
            perms.append(fold(rx - np.outer(rx @ (g @ v), v)))
    full = rows(np.arange(len(rx)))
    assert np.array_equal(full, full.T)
    for p in perms:
        assert np.array_equal(val[p], val)
    return val, full, np.stack(perms), rx, fold


def orbits(P):
    m, n = P.shape
    mat = coo_matrix((np.ones(m * n), (np.tile(np.arange(n), m), P.ravel())), shape=(n, n))
    num, t = connected_components(mat, directed=False)
    return t


def calc(i):
    val, D, perm, rx, fold = acts(i)
    V = np.where(val >= 3)[0]
    lab = np.full(len(val), -1)
    lab[V] = np.arange(len(V))
    P = lab[perm[:, V]]
    n = len(V)
    T = orbits(P)
    B = orbits((P[:, :, None] * n + P[:, None, :]).reshape(len(P), -1)).reshape(n, n)
    Q = D[np.ix_(V, V)]
    assert np.all(Q.diagonal() == 0)
    return V, P, T, B, Q


if __name__ == "__main__":
    for i in range(15):
        V, P, T, B, Q = calc(i)
        print(i, len(V), len(P), len(set(T)), B.max() + 1, np.bincount(T), flush=True)
