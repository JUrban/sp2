"""Independent geometry and averaging checks for the numerical program."""

from itertools import permutations, combinations
import numpy as np
from scipy.special import eval_gegenbauer as C
from blocks import Array, grids
from search import Test, unvec


def z(n, k, t):
    return C(k, (n - 2) / 2, t) / C(k, (n - 2) / 2, 1.0)


def assemble(r, N, q):
    p, t = r.marginal(q)
    x = np.r_[p, t, q]
    a = Test(r, N)
    a.anchored(8)
    b = {}
    for key, n, M, f, s, _ in a.blocks:
        v = M @ x + f
        b[key] = unvec(v, n) if n else v
    return b


def direct(r, N, q):
    from collections import defaultdict

    m = r.m
    # Labelled averaging, without sparse cone storage, symmetry
    # factors, or marginal matrices from the search.
    entry = defaultdict(float)
    for v, w in zip(r.rep, q):
        g = np.zeros((4, 4), int)
        g[np.tril_indices(4, -1)] = v
        g += g.T
        for perm in permutations(range(4)):
            u = tuple(g[np.ix_(perm, perm)][np.tril_indices(4, -1)])
            entry[u] += w / 24
    by = np.array(list(entry))
    wt = np.array(list(entry.values()))
    i, j, k, l, o, h = by.T
    t = r.t[i]
    a, b, c, d, s = r.t[by[:, 1:].T]
    p = np.bincount(i, wt, minlength=m)
    T = np.zeros((m, m, m))
    np.add.at(T, (i, j, k), wt)
    B = assemble(r, N, q)
    np.testing.assert_allclose(
        B["pair",], [1 + (N - 1) * (z(16, h, r.t) @ p) for h in range(1, 19)], atol=2e-8
    )
    for u in range(13):
        X = np.diag(p)
        w = (b - a * t) / np.sqrt((1 - a**2) * (1 - t**2))
        np.add.at(X, (i, j), (N - 2) * wt * z(15, u, w))
        np.testing.assert_allclose(X, B["tri", u], atol=2e-8)
    U = np.array([[1 + t, 1 - t]]).transpose(2, 0, 1)
    A = np.stack((a + b, a - b), axis=1) / np.sqrt(2 * U[:, 0])
    D = np.stack((c + d, c - d), axis=1) / np.sqrt(2 * U[:, 0])
    y = (s - np.sum(A * D, axis=1)) / np.sqrt(
        (1 - np.sum(A * A, axis=1)) * (1 - np.sum(D * D, axis=1))
    )
    np.testing.assert_allclose(abs(y).max(), abs(r.up).max(), atol=1e-10)
    for u in range(9):
        H = np.zeros((m, m * m, m * m))
        np.add.at(H, (i, j * m + k, l * m + o), (N - 3) * wt * z(14, u, y))
        for idx, M in enumerate(H):
            M += np.diag(T[idx].ravel())
            for sign in [1, -1]:
                W = []
                for x, y0 in zip(*np.nonzero(np.triu(r.I[idx] >= 0, int(sign < 0)))):
                    v = np.zeros((m, m))
                    v[x, y0] = 1.0
                    v[y0, x] = sign
                    W.append(v.ravel() / np.linalg.norm(v))
                W = np.array(W)
                np.testing.assert_allclose(W @ M @ W.T, B["anc", idx, sign, u], atol=2.0e-8)
                if sign == 1:
                    left = W
                else:
                    np.testing.assert_allclose(left @ M @ W.T, 0.0, atol=2.0e-8)


def real():
    # Edge midpoints of the positive orthoplex facet, including four-cycles.
    code = np.array(
        [np.eye(16)[list(e)].sum(axis=0) / np.sqrt(2.0) for e in combinations(range(16), 2)]
    )
    N = len(code)
    r = Array([0.0, 0.5], cut=1.00001)
    I = np.zeros((2,) * 6, int) - 1
    I[tuple(r.v.T)] = r.loc
    T = np.rint(2 * code @ code.T).astype(int)
    q = np.zeros(r.kq)
    for i in [0, 1]:
        js = np.where(T[0] == i)[0]
        j = js[0]
        k, l = np.where(T < 2)
        f = (k != 0) & (l != 0) & (k != j) & (l != j)
        k = k[f]
        l = l[f]
        ids = I[i, T[0, k], T[j, k], T[0, l], T[j, l], T[k, l]]
        assert np.min(ids) >= 0
        q += len(js) * np.bincount(ids, minlength=r.kq)
    q /= q.sum()
    direct(r, N, q)
    b = assemble(r, N, q)
    for x in b.values():
        assert (min(x) if x.ndim == 1 else min(np.linalg.eigvalsh(x))) > -1e-10
    print("Real 120-direction example passed")


if __name__ == "__main__":
    real()
    for k in (5, 6):
        r = Array(grids[k])
        q = np.random.default_rng(k).exponential(size=r.kq)
        direct(r, 6000, q / q.sum())
        print("Random test passed on", k, "products")
