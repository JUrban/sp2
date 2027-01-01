"""Complementary normal equations for narrow tests with large supports.

Only the nonnegativity tests uniquely attached to tetrahedron weights
are eliminated. Lift the other blocks involving these columns and the
marginal constraints. Work with the remaining small primal variables and
the dual variables for the lifted rows.
"""

import numpy as np
from custom import Normal
from scipy import sparse
from scipy.linalg.lapack import dsytrf, dsytrs
import time, os


def kron(u, i, j, d):
    return (u[np.ix_(i, i)] * u[np.ix_(j, j)] + u[np.ix_(i, j)] * u[np.ix_(j, i)]) * (
        0.5 * d[:, None] * d
    )


class Dual(Normal):
    def __init__(self, test):
        super().__init__(test)
        r = test.r
        k = r.m + r.kt
        self.V = V = np.r_[np.arange(k), self.N - 1]
        self.U = U = np.arange(k, self.N - 1)
        self.n = len(V)
        assert self.L[:, U].nnz == len(U)
        self.diagonal = self.L[U, U].A1
        self.LK = self.L[:, V].toarray()
        m = len(V) + self.eq
        L = np.zeros(len(self.b), bool)
        self.lift = []
        self.low = []
        for a, (s, i, j, d, ix, A) in enumerate(self.blocks):
            if np.intersect1d(ix, U).size:
                e = m + s.stop - s.start
                self.lift.append((a, slice(m, e), i, j, d))
                m = e
                L[s] = True
            else:
                self.low.append((a, self.G[s][:, V].toarray(), i, j, d))
        self.S = S = np.flatnonzero(L)
        self.keep = np.flatnonzero(~L)
        self.G0 = self.G[self.keep]
        Z = sparse.vstack([self.B, self.G[S]], format="csc")
        self.A = Z[:, V].toarray()
        self.J = Z[:, U].tocsc()
        self.J.sort_indices()
        self.order = m
        self.fast = None
        if os.getenv("GROUP"):
            import ctypes as ct
            from supports import ix as address

            gid = np.arange(m - len(V)) // 8
            offset = (self.eq + 7) // 8
            for a, s, i, j, d in self.lift:
                cells = int((2 * len(i)) ** 0.5) // r.m
                assert (max(j) + 1) == cells * r.m
                gid[s.start - len(V) : s.stop - len(V)] = address(i // cells, j // cells) + offset
            tags = np.ascontiguousarray(gid, np.int32)
            f = ct.CDLL(os.path.join(os.getenv("WC", "."), "buckets.so")).buckets
            f.argtypes = [ct.c_int] * 2 + [ct.c_void_p] * 6 + [ct.c_int]
            f.restype = ct.c_int

            def assembly(K, inv):
                J = self.J
                assert J.indptr.dtype == J.indices.dtype == np.int32
                p = [v.ctypes.data for v in (tags, J.indptr, J.indices, J.data, inv)]
                ok = f(*J.shape, *p, K.ctypes.data + 8 * len(V) * (len(K) + 1), len(K))
                assert ok == 0

            self.fast = assembly
        print("reduced", m, "columns", len(U), "nonzeros", self.J.nnz, flush=True)

    def normal(self, W):
        self.it += 1
        t0 = time.perf_counter()
        di = np.asarray(W["di"]).ravel()
        R = [np.asarray(x) for x in W["rti"]]
        D = [u @ u.T for u in R]
        n = self.n
        inv = (di[self.U] * self.diagonal) ** -2
        K = np.zeros((self.order, self.order), order="F")
        K[n:, :n] = self.A
        if self.fast:
            self.fast(K, inv)
            if self.it == 1 and os.getenv("CHECK"):
                X = (self.J @ sparse.diags(inv) @ self.J.T).toarray()
                assert np.allclose(K[n:, n:], -X, rtol=1.0e-10, atol=1.0e-8)
        else:
            K[n:, n:] = -(self.J @ sparse.diags(inv) @ self.J.T).toarray()
        for a, s, i, j, d in self.lift:
            x = np.asarray(W["r"][a])
            K[s, s] -= kron(x @ x.T, i, j, d)
        K[:n, :n] = self.LK.T @ ((di**2)[:, None] * self.LK)
        for a, G, i, j, d in self.low:
            K[:n, :n] += G.T @ kron(D[a], i, j, d) @ G
        mid = time.perf_counter()
        scale = np.maximum(abs(K.diagonal()), 1.0e-24) ** (-0.5)
        scale[n : n + self.eq] = 1.0 / np.maximum(
            np.linalg.norm(self.A[: self.eq] * scale[:n], axis=1), 1.0e-26
        )
        K *= scale[:, None]
        K *= scale[None, :]
        reg = float(os.getenv("PIVOT", "0"))
        if reg:
            np.fill_diagonal(
                K, K.diagonal() + np.r_[np.full(n, reg), np.full(self.order - n, -reg)]
            )
        lu, piv, info = dsytrf(K, lower=1, lwork=128 * self.order, overwrite_a=1)
        if info:
            raise ArithmeticError("KKT factorization")
        self.tm[0] += mid - t0
        self.tm[1] += time.perf_counter() - mid

        def trans(v, B):
            y = v.copy()
            for u, (s, i, j, d, ix, A) in zip(B, self.blocks):
                X = np.empty_like(u)
                X[i, j] = X[j, i] = v[s] / d
                y[s] = (u.T @ X @ u)[i, j] * d
            return y

        def solve(x, y, z):
            st = time.perf_counter()
            xx = np.asarray(x).ravel()
            yy = np.asarray(y).ravel()
            zz = np.asarray(z).ravel()
            v = zz[self.full] * self.rt
            t = trans(v, D)
            t[: self.lin] *= di**2
            x0 = xx + self.G0.T @ t[self.keep]
            b = x0[self.U]
            rhs = scale * np.r_[x0[self.V], np.r_[yy, v[self.S]] - self.J @ (inv * b)]
            u, info = dsytrs(lu, piv, rhs[:, None], lower=1, overwrite_b=1)
            if info:
                raise ArithmeticError("KKT solve")
            v0 = u.ravel() * scale
            xx[self.V] = v0[:n]
            xx[self.U] = inv * (b - self.J.T @ v0[n:])
            yy[:] = v0[n : n + self.eq]
            s = trans(self.G @ xx - v, R)
            s[: self.lin] *= di
            zz[self.full] = s / self.rt
            self.tm[2] += time.perf_counter() - st

        if os.getenv("SHOW"):
            print(self.it, round(t0 - self.start, 2), self.tm.round(2), flush=True)
        return solve
