import numpy as np
from scipy import sparse as sp
from scipy.sparse.csgraph import connected_components
from pathlib import Path
import sys
import os

os.chdir("duplex")
mode = int(sys.argv[1])
a = np.load(f"base{mode}.npz")
for k in a:
    globals()[k] = a[k]
N = off[-1]
q = len(cnt)
ijk = np.array([I, J, k2])
rng = np.random.default_rng(42)
D = ijk[0] == ijk[1]


def rnd():
    u = rng.normal(size=N)
    return (u + u[adj]) / np.sqrt(weight)


R = rnd() * D
S = rnd()
U = rnd()


def load(i):
    A = sp.load_npz(f"Q{mode}-{i}.npz")
    L = np.arange(off[i], off[i + 1])
    n = len(L)
    j = ijk[1, L]
    B = m[L]
    return A, L, n, j, B


def matrix(A, L, n, j, B, h):
    t = h[A.indices % N]
    val = np.bincount(
        np.repeat(np.arange(n) * n, np.diff(A.indptr)) + A.indices // N,
        weights=t * A.data,
        minlength=n * n,
    )
    M = val.reshape(n, n) * np.sqrt(B[:, None] / B[None, :])
    err = np.max(abs(M - M.T))
    assert err < 1.0e-9, err
    return (M + M.T) * 0.5


def run(i):
    a = load(i)
    A, L, n, j, B = a
    X, Y, Z = [matrix(*a, h) for h in (R, S, U)]
    T = np.zeros((n, n))
    E = np.zeros(n)
    for c in range(q):
        im = np.where(j == c)[0]
        E[im], T[np.ix_(im, im)] = np.linalg.eigh(X[np.ix_(im, im)])
    e, h, ic, count = np.unique(
        E.round(9), return_index=True, return_inverse=True, return_counts=True
    )
    M = T.T @ Y @ T
    W = np.abs(M) > 1e-8
    W |= ic[:, None] == ic
    d, t = connected_components(sp.csr_matrix(W), directed=False)
    modes0 = []
    for l in range(d):
        w = np.where(t == l)[0]
        y = np.unique(ic[w])
        assert np.all(count[y] == count[y[0]])
        z = j[h[y]]
        p = w[0]
        A0 = T[:, w]
        V = np.zeros((n, len(y)))
        for k, o in enumerate(y):
            ix = np.where(ic == o)[0]
            u = T[:, p] if o == ic[p] else T[:, ix] @ M[ix, p]
            assert np.linalg.norm(u) > 1.0e-9
            V[:, k] = u / np.linalg.norm(u)
        u = Z @ V
        err = np.linalg.norm(u - V @ (V.T @ u)) / np.linalg.norm(u)
        modes0.append((min(e[y]), len(y), count[y[0]], err, V, z))
    assert max(m[3] for m in modes0) < 1.0e-6
    print(
        "rep",
        i,
        "b",
        n,
        "ir",
        d,
        "weight",
        sum(m[1] ** 2 for m in modes0),
        "maxErr",
        max(m[3] for m in modes0),
        "maxBlock",
        max(m[1] for m in modes0),
        flush=True,
    )
    f = {}
    for k, (o, l, b, err, v, z) in enumerate(modes0):
        f["e" + str(k)] = o
        f["V" + str(k)] = v
        f["z" + str(k)] = z
    np.savez(f"mode{mode}-" + str(i), **f)


if __name__ == "__main__":
    for arg in sys.argv[2:]:
        run(int(arg))
