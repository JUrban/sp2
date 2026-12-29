import os, itertools, time
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from shell import make

SZ = 4


def near():
    a = []
    for i, j in itertools.combinations(range(16), 2):
        for s, t in itertools.product([-2, 2], repeat=2):
            x = np.zeros(16, dtype=np.int8)
            x[i] = s
            x[j] = t
            a.append(x)
    for h in range(1, 16):
        for c in range(2):
            I = [i for i in range(16) if (h & i).bit_count() % 2 == c]
            for w in itertools.product([-1, 1], repeat=8):
                if sum(w) % 4:
                    continue
                x = np.zeros(16, np.int8)
                x[I] = w
                a.append(x)
    return np.array(a)


def generators():
    # AGL, quadratic signs and a Walsh transform on four positions
    I = np.eye(16, dtype=np.int16)
    q = I[np.arange(16) ^ 1]
    p = I[[(i // 8 + 2 * i) % 16 for i in range(16)]]
    r = I[[i ^ ((i & 1) << 1) for i in range(16)]]
    s = I * np.array([1 - 2 * int(i % 4 == 3) for i in range(16)], np.int16)
    h = np.kron(
        np.eye(4, dtype=np.int16),
        np.array(
            [[1 - 2 * ((i & j).bit_count() % 2) for j in range(4)] for i in range(4)], np.int16
        ),
    )
    return np.array([4 * q, 4 * p, 4 * r, 4 * s, 2 * h])


def pack(v):
    return np.ascontiguousarray(v, dtype=np.int8).view("V16").ravel()


class Group:
    def __init__(self):
        self.v = [np.zeros((1, 16), np.int8), near(), np.load("shell.npy")]
        self.sorted = [pack(v).argsort() for v in self.v]
        self.k = [pack(v[idx]) for v, idx in zip(self.v, self.sorted)]
        self.G = generators()

    def lookup(self, i, x):
        f = pack(x)
        k = self.k[i]
        a = np.minimum(k.searchsorted(f), len(k) - 1)
        return np.where(k[a] == f, self.sorted[i][a], -1)

    def act(self, i, g):
        y = self.v[i] @ g
        assert (y % 4 == 0).all()
        a = self.lookup(i, y // 4)
        assert (a >= 0).all()
        return a

    def trans(self, i):
        n = len(self.v[i])
        acts = np.stack([self.act(i, h) for h in self.G])
        t = np.zeros((n, 16, 16), np.int16)
        t[0] = 4 * np.eye(16, dtype=np.int16)
        seen = np.zeros(n, bool)
        seen[0] = True
        q = [0]
        for j in q:
            for a, g in zip(acts[:, j], self.G):
                if not seen[a]:
                    q.append(a.item())
                    seen[a] = True
                    t[a] = (t[j] @ g) // 4
        print("transitive", i, len(q), flush=True)
        assert seen.all()
        assert np.array_equal(self.v[i][0] @ t, self.v[i] * 4)
        return t, acts

    def stab(self, i, t, act, n=14):
        rng = np.random.default_rng(42)
        u = rng.integers(len(t), size=n)
        g = rng.integers(len(self.G), size=n)
        b = t[u] @ self.G[g] @ np.swapaxes(t[act[g, u]], 1, 2)
        assert (b % 16 == 0).all()
        return b // 16

    def orbits(self, i, h):
        m = len(self.v[i])
        a = np.stack([self.act(i, g) for g in h])
        M = coo_matrix(
            (np.ones(a.size, dtype=np.int8), (np.tile(np.arange(m), len(h)), a.ravel())),
            shape=(m, m),
        )
        n, c = connected_components(M, directed=False)
        print("orbits", i, n, np.bincount(c)[:30], flush=True)
        return c


if __name__ == "__main__":
    U = Group()
    data = {}
    for i in range(3):
        t, a = U.trans(i)
        data["t" + str(i)] = t
        H = U.G if i == 0 else U.stab(i, t, a)
        for j in range(3):
            c = U.orbits(j, H)
            data["c%d%d" % (i, j)] = c
            m = np.unique(c, return_index=True)[1]
            print(U.v[j][m] @ U.v[i][0])
    np.savez("group", **data)
