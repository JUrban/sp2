"""Blockwise factorization for the numerical search only.
CVXOPT's scaled KKT system reduced to normal equations. The
nonzero columns repeat in blocks of cuts on related triangle types."""

import cvxopt as cv
import cvxopt.misc as cvm
import numpy as np
from scipy import sparse
from scipy.linalg.blas import dsyrk
from scipy.linalg import cho_factor, cho_solve
import os, time


def sp(M):
    if isinstance(M, cv.spmatrix):
        return sparse.csr_matrix((np.ravel(M.V), (np.ravel(M.I), np.ravel(M.J))), shape=M.size)
    return sparse.csr_matrix(np.asarray(M))


def columns(M, block=512):
    for i in range(0, M.shape[0], block):
        B = M[i : i + block]
        ix = np.unique(B.indices)
        if ix.size:
            yield slice(i, i + B.shape[0]), ix, B[:, ix].toarray(order="C")


def setup(c, G, h, dims, A, b):
    debug = int(os.getenv("DEBUG", "0"))
    reg = float(os.getenv("REG", "1.e-14"))
    t0 = time.time()
    l = dims["l"]
    nq = len(dims["q"])
    assert all(v == 3 for v in dims["q"])
    ll = l + 3 * nq
    S = dims["s"]
    n = G.size[1]
    G = sp(G)
    G.eliminate_zeros()
    p, A = A.size[0], sp(A).toarray()
    ss = ll + sum(d * (d + 1) // 2 for d in S)
    rows = list(columns(G[:l], int(os.getenv("BLK", "256"))))
    qs = []
    for i in range(0, nq, 256):
        count = min(nq - i, 256)
        sl = slice(l + 3 * i, l + 3 * (i + count))
        B = G[sl]
        ix = np.unique(B.indices)
        qs.append((slice(i, i + count), sl, ix, B[:, ix].toarray().reshape(count, 3, len(ix))))
    J = np.array([1.0, -1.0, -1.0])
    ps = []
    a = u = ll
    for d in S:
        B = G[a : a + d * d]
        ix = np.unique(B.indices)
        m = cv.matrix(B[:, ix].toarray())
        e = u + d * (d + 1) // 2
        ps.append((slice(u, e), ix, m, d))
        a += d * d
        u = e
    if debug:
        print("block solver", l, n, p, len(rows), list(S), round(time.time() - t0, 2), flush=True)
    pack = cv.matrix(0.0, (ss, 1))
    nn = cv.matrix(0.0, (0, 1))

    def factor(W):
        t = time.time()
        dg = np.ravel(W["di"])
        M = np.zeros((n, n))
        blocks = []

        def add(ix, sl, B):
            blocks.append((ix, sl, B))
            g = dsyrk(1.0, B.T, lower=1)
            M[np.ix_(ix, ix)] += g

        for sl, ix, Gc in rows:
            add(ix, sl, dg[sl, None] * Gc)
        if nq:
            # Lorentz block W = beta (2 vv' - J), v' J v = 1.
            bet = np.array(W["beta"]).reshape(nq, 1, 1)
            u = np.array([np.ravel(v) for v in W["v"]]) * J[None, :]
            F = (2 * u[:, :, None] * u[:, None, :] - np.diag(J)) / bet
            for I, sl, ix, gq in qs:
                add(ix, sl, (F[I] @ gq).reshape(-1, len(ix)))
        for k, (sl, ix, m, d) in enumerate(ps):
            v = cv.matrix(m)
            Q = dict(d=nn, di=nn, beta=[], v=[], r=[W["r"][k]], rti=[W["rti"][k]])
            cvm.scale(v, Q, trans="T", inverse="I")
            cvm.pack2(v, dict(l=0, q=[], s=[d]))
            # pack2 stores the packed columns with the stride of the original.
            B = np.asarray(v)[: sl.stop - sl.start, :]
            add(ix, sl, np.array(B, copy=True, order="C"))
        diag = 1 / np.maximum(np.sqrt(M.diagonal()), 1.0e-28)
        D = diag[:, None] * M * diag[None, :]
        first = 0
        while True:
            try:
                L = cho_factor(D, lower=True, check_finite=False)
                break
            except np.linalg.LinAlgError:
                first += 1
                if first > 5:
                    raise
                D.ravel()[:: n + 1] += reg * 10**first

        def inv(b):
            if b.ndim == 1:
                return diag * cho_solve(L, diag * b, check_finite=False)
            return diag[:, None] * cho_solve(L, diag[:, None] * b, check_finite=False)

        U = inv(A.T)
        if p:
            C = cho_factor(A @ U, lower=True, check_finite=False)
        if debug > 1:
            print("factor", round(time.time() - t, 4), first, flush=True)

        def solve(x, y, z):
            cvm.scale(z, W, trans="T", inverse="I")
            cvm.pack(z, pack, dims)
            r = np.ravel(pack)
            h = np.array(x).ravel()
            for ix, sl, B in blocks:
                h[ix] += B.T @ r[sl]
            v = inv(h)
            if p:
                w = cho_solve(C, A @ v - np.ravel(y), check_finite=False)
                v -= U @ w
                y[:] = cv.matrix(w)
            x[:] = cv.matrix(v)
            for ix, sl, B in blocks:
                r[sl] = B @ v[ix] - r[sl]
            cvm.unpack(pack, z, dims)

        return solve

    return factor
