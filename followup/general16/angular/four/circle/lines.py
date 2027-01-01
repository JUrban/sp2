"""Numerical four-point tests on lines, with independent sign changes."""

import numpy as np
from itertools import product, permutations
from scipy import sparse
import os, sys
from blocks import actions, edges
from search import Test, zero, join, rows, eye
from supports import g, ix, off, smat
from extra import moment
from scan import run


grids = {
    3: [0.5, 0.25, 0.0],
    13: [0.5, 0.185, 0.0],
    4: [0.5, 0.32, 0.153, 0.0],
    14: [0.5, 0.30, 0.15, 0.0],
    24: [0.5, 0.29, 0.145, 0.0],
    34: [0.5, 0.35, 0.17, 0.0],
    44: [0.5, 0.28, 0.126, 0.0],
    54: [0.5, 0.25, 0.125, 0.0],
    64: [0.5, 0.375, 0.25, 0.125],
    74: [0.5, 0.34, 0.19, 0.075],
    5: [0.5, 0.375, 0.25, 0.125, 0.0],
    15: [0.5, 0.355, 0.235, 0.12, 0.0],
    25: [0.5, 0.34, 0.225, 0.113, 0.0],
    35: [0.5, 0.385, 0.26, 0.14, 0.0],
}


def representatives(m, z, n):
    # Integers in +/-{1,..,m0} and possibly 0
    k = m - z
    e = n * (n - 1) // 2
    P = np.arange(-k, k + 1, dtype=np.int16)
    if not z:
        P = P[P != 0]
    M = np.array(np.meshgrid(*([P] * e), indexing="ij")).reshape(e, -1).T
    # Compare one permutation at a time
    labels = actions if n == 4 else np.array(list(permutations(range(3))))
    W = (2 * k + 1) ** np.arange(e - 1, -1, -1, dtype=np.int64)
    code = M @ W
    for A in labels:
        R = code <= M[:, A] @ W
        code = code[R]
        M = M[R]
    for v in product([1, -1], repeat=n - 1):
        a = (1,) + v
        s = np.array([a[i] * a[j] for i, j in edges[:e]])
        for A in labels:
            R = code <= M[:, A] @ (s * W)
            code = code[R]
            M = M[R]
    return M


def label(U, m):
    return np.where(U == 0, m - 1, abs(U) - 1).astype(int)


def signed(U, t):
    return np.sign(U) * t[label(U, len(t))]


def orient(x):
    return np.where(x < 0, -1.0, 1.0)


class Lines:
    def __init__(self, t):
        self.t = t = np.array(t, float)
        self.m = m = len(t)
        assert np.all(t[:-1] > t[1:]) and 0 <= t[-1] and t[0] == 0.5
        self.z = z = int(t[-1] == 0.0)
        V = self.V = representatives(m, z, 3)
        Q = representatives(m, z, 4)
        A = np.tile(np.eye(4), (len(Q), 1, 1))
        for i, (a, b) in enumerate(edges):
            A[:, a, b] = A[:, b, a] = signed(Q[:, i], t)
        d = np.linalg.det(A)
        cut = float(os.getenv("CUT", "-1.e-10"))
        self.rep = Q = Q[d > cut]
        self.kt = len(V)
        self.kq = len(Q)
        self.lo = smat(label(V, m).ravel(), np.repeat(np.arange(self.kt), 3), 1 / 3.0, (m, self.kt))

        # Triangle type given by magnitudes and sign product.
        def canon(J):
            v = np.sort(abs(J).astype(np.int64), axis=1)
            return v @ ((m + 1) ** np.arange(3)) * 3 + np.sign(np.prod(J, axis=1))

        c = canon(V)
        assert len(np.unique(c)) == self.kt
        pos = np.argsort(c)
        i = canon(np.vstack([Q[:, H] for H in [[0, 1, 2], [0, 3, 4], [1, 3, 5], [2, 4, 5]]]))
        f = pos[np.searchsorted(c[pos], i)]
        assert np.all(c[f] == i)
        self.L = smat(f, np.tile(np.arange(self.kq), 4), 0.25, (self.kt, self.kq))
        used = np.flatnonzero(self.L.sum(axis=1).A1 > 0)
        self.L = self.L[used]
        self.lo = self.lo[:, used]
        self.V = V[used]
        self.kt = len(used)
        print(
            "lines",
            t,
            "triangle types",
            self.kt,
            "tetrahedron types",
            self.kq,
            "singular",
            sum(abs(d[d > cut]) < 1.0e-9),
            flush=True,
        )

    def marginal(self, q):
        v = self.L @ q
        return self.lo @ v, v


class Model(Test):
    def __init__(self, r, N):
        self.r = r
        self.N = N
        self.blocks = []
        m = r.m
        t = r.t
        v = r.kt
        u = r.kq
        self.nvar = m + v + u
        self.E = rows(
            [
                join([sparse.csc_matrix(np.ones((1, m))), zero(1, v + u)]),
                join([sparse.eye(m), -r.lo, zero(m, u)]),
                join([zero(v, m), sparse.eye(v), -r.L]),
            ]
        )
        self.h = np.r_[1.0, np.zeros(m + v)]
        d = int(os.getenv("SINGLE", "20"))
        Z = g(t, d)[2::2] * (N - 1)
        self.block(("pair",), 0, join([sparse.csc_matrix(Z), zero(len(Z), v + u)]), 1.0, 1.0, 1.0)
        if not (e := int(os.getenv("STAR", "16"))):
            return
        a, b, c = np.vstack([np.roll(r.V, j, axis=1) for j in range(3)]).T
        i, j = label(a, m), label(b, m)
        k = np.tile(np.arange(v), 3)
        x, y, z = signed(a, t), signed(b, t), signed(c, t)
        H = g((z - x * y) * orient(x) * orient(y) / np.sqrt((1 - x * x) * (1 - y * y)), e, 15)
        for h, row in enumerate(H):
            n = m - (h % 2) * r.z
            valid = (i < n) & (j < n)
            B = smat(
                ix(i[valid], j[valid]),
                k[valid],
                (N - 2) / 3.0 * row[valid] * off(i[valid], j[valid]),
                (n * (n + 1) // 2, v),
            )
            l = np.arange(n)
            A = smat(ix(l, l), l, 1.0, (n * (n + 1) // 2, m))
            self.block(
                ("tri", h),
                n,
                join([A*(1.-float(os.getenv("SHARE","0"))), B, zero(n * (n + 1) // 2, u)]),
                0.0,
                eye(n),
                m / (max(N * 0.4**h, 1.0) ** 0.35),
                1 / m,
            )


def frames(r, N):
    t, m = r.t, r.m
    T, Q = r.V, r.rep
    J = np.arange(m)
    U = np.ones(m)
    L = [(J, J, J, U, np.vstack([U, t, t, U]))]
    for k in range(3):
        a, b, c = np.roll(T, k, axis=1).T
        x, y, z = signed(a, t), signed(b, t), signed(c, t)
        A = np.vstack([np.ones(r.kt), abs(y), abs(x), orient(x) * orient(y) * z])
        L.append(
            (label(a, m), label(b, m), m + np.arange(r.kt), np.full(r.kt, 2 * (N - 2) / 3.0), A)
        )
        perm = actions[actions[:, 0] == k][0]
        a, b, c, d, e, f = Q[:, perm].T
        x, y, z, u, v, w = signed(Q[:, perm], t).T
        A = np.vstack([y, u * orient(w), z * orient(x), v * orient(x) * orient(w)])
        L.append(
            (
                label(a, m),
                label(f, m),
                m + r.kt + np.arange(r.kq),
                np.full(r.kq, (N - 2) * (N - 3) / 6.0),
                A,
            )
        )
    i, j, col, W, A = map(np.hstack, zip(*L))
    a, b, c, d = A
    X = 0.5 * np.vstack(
        [
            (a + b + c + d) / np.sqrt((1 + t[i]) * (1 + t[j])),
            (a - b + c - d) / np.sqrt((1 + t[i]) * (1 - t[j])),
            (a + b - c - d) / np.sqrt((1 - t[i]) * (1 + t[j])),
            (a - b - c + d) / np.sqrt((1 - t[i]) * (1 - t[j])),
        ]
    )
    return i, j, col, W, X


def filtered(f, r, p, q, K):
    if not r.z:
        return K
    if (p + q) % 2:
        raise ValueError
    i, j, col, W, _ = f
    D = np.arange(K.shape[1]) % 2 != ((p - q) // 2) % 2
    H = K.copy()
    H[(i[:, None] == r.m - 1) & D[None, :]] = 0.0
    H.transpose(0, 2, 1)[(j[:, None] == r.m - 1) & D[None, :]] = 0.0
    # Fill the artificial empty rows by the corresponding diagonal mass.
    Y = H[r.m - 1]
    Y[D, D] = 1.0
    return H


def full(A, D):
    r = A.r
    T = frames(r, A.N)
    moment(A, T, 0, 0, np.ones((len(T[0]), 1, 1)))
    for p, q, K in run(T[-1], D):
        if (p + q) % 2:
            continue
        if p+q>int(os.getenv("HASM",D)) and q>int(os.getenv("SECOND","1")):
            continue
        moment(A, T, p, q, filtered(T, r, p, q, K))


def main():
    key, N, D = map(int, sys.argv[1:4])
    r = Lines(grids[key])
    A = Model(r, N)
    full(A, D)
    from axis import solve

    solve(A)


if __name__ == "__main__":
    main()
