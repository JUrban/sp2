"""Build the narrow common-contact problem fixing a potential extra y of norm 3."""

import numpy as np
from scipy import sparse as sp
from scipy.sparse.csgraph import connected_components
import os, sys

code = 9 ** np.arange(16)
d = np.load("../base.npz")
A, P, Y = (d[k] for k in ("A", "P", "Y"))
X = np.load("../contact.npz")["X"]
y = Y[0]
o = A[A @ y == 8]
G = np.load("../lg3.npz")["h"]
assert (y @ G == 4 * y).all()


def make():
    D = X[X @ y == 6]
    J = D @ o.T == 12
    rr = J.sum(1)
    return [D[rr == 1], D[rr == 2]]


tables = make()
n = np.array(list(map(len, tables)))
start = np.r_[0, np.cumsum(n)]
Z = np.concatenate(tables)
base = start[:-1]
V = Z[base]
N = len(Z)


def perms(U):
    key = Z @ code
    k = np.argsort(key)
    K = key[k]
    return np.stack([k[np.searchsorted(K, Z @ (u @ code) // 4)] for u in U])


def build():
    act = perms(G)
    rng = np.random.default_rng(2027)
    for j in range(len(n)):
        T = np.zeros((N, 16, 16), np.int16)
        T[base[j]] = np.eye(16, dtype=np.int16) * 4
        seen = np.zeros(N, bool)
        seen[base[j]] = True
        q = [base[j]]
        for k in q:
            for a, h in zip(act[:, k], G):
                if not seen[a]:
                    q.append(a)
                    T[a] = (T[k] @ h) // 4
                    seen[a] = True
        assert len(q) == n[j]
        s = rng.choice(q, size=11)
        h = rng.integers(len(G), size=len(s))
        U = T[s] @ G[h] @ T[act[h, s]].transpose(0, 2, 1) // 16
        assert (V[j] @ U == 4 * V[j]).all()
        f = perms(U)
        M = sp.coo_matrix(
            (np.ones(f.size, dtype=np.int8), (np.tile(np.arange(N), len(f)), f.ravel())),
            shape=(N, N),
        )
        k, c = connected_components(M, directed=False)
        p = np.unique(c, return_index=True)[1]
        print(j, len(q), k, np.bincount(np.searchsorted(start[1:], p + 1)), flush=True)
        np.savez(f"lg{j}.npz", c=c, p=p, s=np.bincount(c), h=U)


if __name__ == "__main__":
    build()
