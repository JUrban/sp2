"""Numerical feasibility search for four-point arrays. Not a verifier."""

import os, sys, time, json
from pathlib import Path
import numpy as np
from scipy import sparse
import clarabel as cl
from blocks import Array, grids, tri_num, ix
from supports import settings


def join(L):
    return sparse.hstack(L, format="csc")


def rows(L):
    return sparse.vstack(L, format="csc")


def zero(n, m):
    return sparse.csc_matrix((n, m))


def eye(n):
    v = np.zeros(tri_num(n))
    v[ix(np.arange(n), np.arange(n))] = 1.0
    return v


def unvec(v, n):
    x = np.zeros((n, n))
    x[np.tril_indices(n)] = v / np.sqrt(2)
    x += np.tril(x, -1).T
    x[np.arange(n), np.arange(n)] *= np.sqrt(2)
    return x


class Test:
    def __init__(self, r, N):
        self.r, self.N = r, N
        R = r.tri
        m = r.m
        u = r.kt
        v = r.kq
        b = m + u + v
        self.nvar = b
        self.E = rows(
            [join([R.init[: m + 1], zero(m + 1, v)]), join([zero(u, m), sparse.eye(u), -r.L])]
        )
        self.h = np.r_[R.h[: m + 1], np.zeros(u)]
        self.blocks = []
        Y = join([sparse.csc_matrix((N - 1) * R.Y), zero(R.d, u + v)])
        self.block(("pair",), 0, Y, np.ones(R.d), np.ones(R.d), R.pfac)
        A = R.dv + R.F * ((N - 2) / R.scal)
        for h in range(R.e + 1):
            D = A[R.d + R.nt * h : R.d + R.nt * (h + 1)] / R.tfac[h]
            self.block(
                ("tri", h), m, join([D, zero(R.nt, v)]), 0.0, eye(m), m * R.tfac[h], weight=1 / m
            )

    def block(self, label, n, M, b, slack, scale, weight=1.0):
        s = M.shape[0]
        self.blocks.append(
            (
                label,
                n,
                M,
                np.broadcast_to(b, s),
                np.broadcast_to(slack * weight, s),
                np.broadcast_to(scale, s),
            )
        )

    def anchored(self, d):
        N = self.N
        r = self.r
        m = r.m
        for key, n, D, A in r.anchor(d):
            s = m**3 / (max(N * 0.4 ** key[2], 1.0)) ** 0.35
            M = join([zero(tri_num(n), m), D, A * (N - 3)])
            self.block(("anc", *key), n, M, 0.0, eye(n), s, weight=1 / m**3)

    def form(self):
        r = self.r
        m = r.m
        n = self.nvar
        cones = [cl.ZeroConeT(len(self.h)), cl.NonnegativeConeT(n)]
        A = [join([self.E, zero(len(self.h), 1)]), join([-sparse.eye(n), zero(n, 1)])]
        b = [self.h, np.zeros(n)]
        for label, s, M, f, sl, scale in self.blocks:
            W = join([-M, sparse.csc_matrix(sl[:, None])])
            A.append(sparse.diags(scale) @ W)
            b.append(f * scale)
            cones.append(cl.PSDTriangleConeT(s) if s else cl.NonnegativeConeT(len(f)))
        return rows(A), np.concatenate(b), cones

    def solve(self):
        tic = time.perf_counter()
        A, b, cones = self.form()
        print("conic", A.shape, A.nnz, "cones", len(cones), flush=True)
        par = settings()
        par.max_threads = int(os.getenv("THREADS", "1"))
        par.direct_solve_method = os.getenv("SOLVER", "auto")
        obj = np.r_[np.zeros(self.nvar), -1.0]
        solver = cl.DefaultSolver(zero(len(obj), len(obj)), obj, A, b, cones, par)
        print("built", round(time.perf_counter() - tic, 2), solver.get_info().linsolver, flush=True)
        res = solver.solve()
        print(
            "solution",
            self.N,
            res.status,
            res.iterations,
            round(time.perf_counter() - tic, 2),
            -res.obj_val,
            -res.obj_val_dual,
            res.r_prim,
            res.r_dual,
            flush=True,
        )
        self.x = np.array(res.x)[:-1]
        self.q = self.x[-self.r.kq :]
        self.res = res
        return res

    def check(self, q=None):
        if q is None:
            q = self.q
        p, t = self.r.marginal(q)
        x = np.r_[p, t, q]
        print("raw", np.min(q), sum(q), p.round(7), np.max(abs(self.E @ x - self.h)), flush=True)
        for lab in dict.fromkeys(z[0][0] for z in self.blocks):
            stats = []
            for key, n, M, f, s, _ in self.blocks:
                if key[0] != lab:
                    continue
                v = M @ x + f
                if n:
                    h = np.linalg.eigvalsh(unvec(v, n))[0]
                    if np.max(s) > 0:
                        h /= np.max(s)
                else:
                    h = min(v)
                stats.append((h, key[1:]))
            print(lab, "worst", sorted(stats)[:4], flush=True)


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
    a.solve()
    a.check()
    if name := os.getenv("SAVE"):
        np.savez(name, t=t, q=a.q, N=N, rep=r.rep)


if __name__ == "__main__":
    main()
