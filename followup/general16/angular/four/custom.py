"""Numerical cross-check of the finite conic fits, using CVXOPT plus a
Schur complement assembled for the small exchange-symmetry sectors.
"""

import numpy as np
import ctypes
import os

dll = None
if path := os.getenv("PACK"):
    dll = ctypes.CDLL(path)
    dll.accumulate.argtypes = [ctypes.c_void_p] + [ctypes.c_int] * 4 + [ctypes.c_void_p] * 4
    dll.accumulate.restype = None
from scipy import sparse
from scipy.linalg.lapack import dsytrf, dsytrs
import cvxopt as cv
import sys, time
from search import Test
from blocks import Array, grids

blas = None
if dll and hasattr(dll, "panels"):
    from pathlib import Path
    import scipy

    # In this optional path the handle must use LP64 interface dimensions.
    lib = next(
        (Path(scipy.__file__).resolve().parents[1] / "scipy.libs").glob("libscipy_openblas-*.so"),
        None,
    )
    if lib is not None:
        blas = ctypes.CDLL(str(lib)).scipy_cblas_dgemm
        dll.panels.argtypes = [ctypes.c_void_p] + [ctypes.c_int] * 4 + [ctypes.c_void_p] * 5
        dll.panels.restype = ctypes.c_int


def cvsp(a):
    x = a.tocoo()
    return cv.spmatrix(x.data, x.row.astype(np.int64), x.col.astype(np.int64), a.shape)


def scale(A, b, reps):
    u = np.ones(len(b))
    v = np.ones(A.shape[1])
    M = A.copy()
    for _ in range(7):
        r = np.sqrt(1 / np.maximum(np.abs(M).max(axis=1).toarray().ravel(), 1.0e-12))
        if os.getenv("EMPTY"):
            r[r == 1.0e6] = 1.0
        for k, l in reps:
            r[k : k + l] = np.exp(np.mean(np.log(r[k : k + l])))
        s = np.sqrt(1 / np.maximum(np.abs(M).max(axis=0).toarray().ravel(), 1.0e-12))
        M = sparse.diags(r) @ M @ sparse.diags(s)
        u *= r
        v *= s
    return M, b * u, u, v


class Normal:
    def __init__(self, test):
        self.test = test
        self.start = time.perf_counter()
        b = test.nvar
        ns = [s for _, s, *_ in test.blocks if s]
        eq = len(test.h)
        A, rhs, cones = test.form()
        linear = [np.arange(eq, eq + b)]
        psd = []
        k = eq + b
        for _, n, _, f, *_ in test.blocks:
            sel = np.arange(k, k + len(f))
            k += len(f)
            (psd if n else linear).append(sel)
        idx = np.concatenate([np.arange(eq)] + linear + psd)
        self.idx = idx
        self.eq = eq
        lin = sum(map(len, linear))
        self.lin = lin
        self.ns = ns
        self.N = b + 1
        self.dim = dict(l=lin, s=ns, q=[])
        self.c = np.r_[np.zeros(b), -1.0]
        first = np.cumsum([lin] + [len(p) for p in psd])
        M, r, u, v = scale(A[idx], rhs[idx], [(i + eq, len(p)) for i, p in zip(first, psd)])
        self.u, self.v = u, v
        self.c *= v
        self.B = M[:eq].tocsc()
        self.E = self.B.toarray()
        self.r = r[:eq]
        self.G = M[eq:].tocsc()
        self.b = r[eq:]
        self.L = self.G[:lin]
        self.blocks = []
        self.full = [np.arange(lin)]
        self.rt = [np.ones(lin)]
        a = lin
        for k, n, I in zip(first, ns, psd):
            j, i = np.tril_indices(n)
            d = np.where(i == j, 1.0, 2**0.5)
            self.full.append(a + j + i * n)
            a += n * n
            self.rt.append(d)
            R = self.G[k : k + len(I)]
            ix = np.flatnonzero(np.diff(R.indptr))
            A = R[:, ix].tocsc()
            self.blocks.append((slice(k, k + len(I)), i, j, d, ix, A))
        self.fulls = a
        self.full = np.concatenate(self.full)
        self.rt = np.concatenate(self.rt)
        self.packed = sparse.csc_matrix(
            (1.0 / self.rt, (self.full, np.arange(len(self.full)))), shape=(a, len(self.full))
        )
        self.mt = np.sum([len(ix) ** 2 for _, i, j, d, ix, R in self.blocks])
        self.patt = [
            (A.indices.astype("i"), np.repeat(ix, np.diff(A.indptr)).astype("i"), A.data)
            for s, i, j, d, ix, A in self.blocks
        ]
        self.kinds = [
            (n // test.r.m if key[0] == "global" else n if key[0] == "poly" else 0)
            for key, n, *_ in test.blocks
            if n
        ]
        self.it = 0
        self.tm = np.zeros(4)

    def normal(self, W):
        self.it += 1
        start = time.perf_counter()
        di = np.asarray(W["di"]).ravel()
        R = [np.asarray(x) for x in W["rti"]]
        D = [u @ u.T for u in R]
        n = self.N
        K = np.zeros((n + self.eq, n + self.eq), order="F")
        K[:n, :n] = (self.L.T @ sparse.diags(di**2) @ self.L).toarray()
        K[n:, :n] = self.E
        for U, (s, i, j, d, ix, A), patt, kind in zip(D, self.blocks, self.patt, self.kinds):
            if blas and kind >= 2:
                if dll.panels(
                    K.ctypes.data,
                    len(K),
                    len(U),
                    kind,
                    A.nnz,
                    *[x.ctypes.data for x in patt],
                    U.ctypes.data,
                    blas,
                ):
                    raise ArithmeticError("panel assembly")
                continue
            if dll:
                assert U.flags.c_contiguous
                dll.accumulate(
                    K.ctypes.data,
                    len(K),
                    len(U),
                    len(i),
                    A.nnz,
                    *[x.ctypes.data for x in patt],
                    U.ctypes.data,
                )
                continue
            H = (U[np.ix_(i, i)] * U[np.ix_(j, j)] + U[np.ix_(i, j)] * U[np.ix_(j, i)]) * (
                0.5 * d[:, None] * d
            )
            K[np.ix_(ix, ix)] += A.T @ (A.T @ H).T
        mid = time.perf_counter()
        h = np.maximum(K.diagonal()[:n], 1e-40) ** -0.5
        a = np.r_[h, 1 / np.maximum(np.linalg.norm(self.E * h, axis=1), 1.0e-25)]
        K *= a[:, None]
        K *= a[None]
        reg = float(os.getenv("PIVOT", "0"))
        if reg:
            K[np.arange(n), np.arange(n)] += reg
        lu, piv, info = dsytrf(K, lower=1, lwork=128 * len(a), overwrite_a=1)
        if info:
            raise ArithmeticError("KKT factorization")
        self.tm[0] += mid - start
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
            rhs = a * np.r_[xx + self.G.T @ t, yy]
            u, info = dsytrs(lu, piv, rhs[:, None], lower=1, overwrite_b=1)
            if info:
                raise ArithmeticError("KKT solve")
            v0 = u.ravel() * a
            xx[:] = v0[:n]
            yy[:] = v0[n:]
            r = trans(self.G @ xx - v, R)
            r[: self.lin] *= di
            zz[self.full] = r / self.rt
            self.tm[2] += time.perf_counter() - st

        if os.getenv("SHOW"):
            print(self.it, round(start - self.start, 2), self.tm.round(2), flush=True)
        return solve

    def solve(self):
        print(
            "order",
            self.N,
            "work",
            self.mt,
            "cones",
            len(self.ns),
            "build",
            round(time.perf_counter() - self.start, 2),
            flush=True,
        )
        cv.solvers.options["show_progress"] = bool(os.getenv("VERBOSE"))
        cv.solvers.options["maxiters"] = int(os.getenv("MAXIT", "60"))
        cv.solvers.options["refinement"] = int(os.getenv("REFINE", "1"))
        tol = float(os.getenv("TOL", "1.e-8"))
        for k in ("abstol", "reltol", "feastol"):
            cv.solvers.options[k] = tol
        result = cv.solvers.conelp(
            cv.matrix(self.c),
            cvsp(self.packed @ self.G),
            cv.matrix(self.packed @ self.b),
            self.dim,
            cvsp(self.B),
            cv.matrix(self.r),
            kktsolver=self.normal,
        )
        print(
            "solved",
            self.test.N,
            result["status"],
            round(time.perf_counter() - self.start, 2),
            self.tm.round(2),
            result["iterations"],
            -result["primal objective"],
            -result["dual objective"],
            result["primal infeasibility"],
            result["dual infeasibility"],
            flush=True,
        )
        self.z = np.empty(len(self.u))
        self.z[self.idx] = (
            np.r_[
                np.asarray(result["y"]).ravel(),
                np.asarray(result["z"]).ravel()[self.full] * self.rt,
            ]
            * self.u
        )
        self.x = np.asarray(result["x"]).ravel() * self.v
        self.test.x = self.x[:-1]
        self.test.q = self.test.x[-self.test.r.kq :]
        return result


def main():
    m, N, d = map(int, sys.argv[1:4])
    t = grids[m]
    r = Array(t, cut=float(os.getenv("CUT", ".9999")))
    r.summary()
    a = Test(r, N)
    if d >= 0:
        a.anchored(d)
    if os.getenv("EXTRA"):
        from extra import apply

        apply(a, os.environ["EXTRA"])
    u = Normal(a)
    u.solve()
    a.check()
    if name := os.getenv("SAVE"):
        np.savez(name, t=t, q=a.q, N=N, rep=r.rep, x=u.x, z=u.z)


if __name__ == "__main__":
    main()
