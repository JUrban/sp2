"""Numerical discovery for the cyclic kernels. The proof checks the stored rounded matrices."""

import json, sys, time
from pathlib import Path
from itertools import combinations_with_replacement
from math import ceil
import numpy as np
from scipy import sparse
import cvxpy as cp

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parents[1] / "cone"))
import fit as co

const = [
    (3200, [0.00569, 0.00010, 0.000002, 0.00000001], [0.00053, 3.0e-8, 1.0e-9]),
    (4400, [0.0039, 0.000068, 0.0000034, 0.00000001], [0.00032, 3.0e-9, 1.0e-9]),
]


def tables(c, ext=0, est=95):
    return [(1 / C, np.array([*w, w[-1]]), np.array([*v, v[-1], v[-1]]), 0) for C, w, v in const]


class K(co.Kernel):
    def __init__(self, c, X, k=4, L=4, h=1, M=0, l=0):
        super().__init__(c, X, k, L, extra=range(h))
        self.h = h
        self.M = M
        self.l = l

    def basis(self, t):
        a = co.chebvander((2 * t - self.c - self.X) / (self.X - self.c), self.k)
        a[t < 1.01] = 0
        if self.h:
            f = co.chebvander((2 * t - self.c - 2) / (2 - self.c), self.h - 1)
            f[(t < 1.01) | (t >= 2)] = 0
            a = np.column_stack([a, f])
        return a

    def prog(self, mode, U, V, H, L, slack=2.0e-8, ext=0, est=95):
        self.i = mode
        self.mdeg = 7
        self.Mat = [
            cp.Variable((self.dim + (j == 0),) * 2, symmetric=True) for j in range(self.L + 1)
        ]
        M = self.Mat
        blocks = cp.hstack([A[self.ri, self.ci] for A in [M[0][1:, 1:], *M[1:]]])
        yn = cp.hstack((M[0][0, 0], M[0][0, 1:], blocks))
        h = cp.Variable(3, nonneg=True)
        lam = cp.Variable(8)
        self.tb = tables(self.c, ext, est)
        self.theta = theta = cp.Variable(len(self.tb), nonneg=True)
        self.var = cp.hstack((h, lam, yn, theta))
        self.offvar = cp.hstack((blocks, theta))
        self.hv = h
        self.lam = lam
        cost = cp.sum(lam[1:]) + yn[0] - h @ np.array([631.8, 2160, 19440 / 43])
        con = [B >> slack * np.eye(B.shape[0]) for B in M]
        ep = cp.Variable()
        N = 3900
        if mode == 2:
            con.append(cp.sum(h) == 0.01)
            s = 0
            cost += ep
        else:
            con.append(cp.sum(h) <= 0.00796)
            s = [625, 33.65][mode]
            pen = 0.18
            cost += ep + [1.087, 2.60][mode] + 1.189 + pen + 0.0002135 * 1710 - 3 - 0.62 * 4.5 / 43
        con.append(lam[1:] >= 0)
        bet = np.array([L / A for A, B, D, _ in self.tb])
        con.append(s + bet @ theta - N * H * h[0] >= 0) if H <= 0 else con.append(lam[0] >= 0)
        con.extend(ep >= (v - 1) * lam[0] + (s + bet @ theta - N * H * h[0]) / v for v in (U, V))
        self.con = con
        self.cost = cost
        self.obj = cp.Minimize(cost + sum(cp.trace(B) for B in M) * 1e-8)

    def diagvals(self, a):
        A, b = super().diagco(a)
        if self.i != 2:
            t = -a
            b -= (0.0002135 - 0.0000386) * np.where(
                a > 1.01, (t * t - 1) * (t * t - 4) * (0.25 - t * t * 0.05 - 11 * t / 80), 0
            )
        return np.column_stack([A] + [-((a >= 1.5) & (a < 2)).astype(float) for _ in self.tb] + [b])


class Two(K):
    def __init__(self, c, X, k=4, L=5, b=1, fac=(), size=5, m=0):
        super().__init__(c, X, k, L, b + len(fac))
        self.fac = fac
        self.h = b
        self.size = size
        self.m = m

    def basis(self, t):
        a = super().basis(t)
        return np.column_stack([a] + [(t == x) * (0.4 if abs(x) == 2 else 0.16) for x in self.fac])

    def vals(self, t, u, v):
        a = co.Kernel.fields(self, t, u, v)
        i = np.clip(np.round(v + 2).astype(int), 0, 4)
        t0 = t >= self.c - 1.0e-7
        u0 = u >= self.c - 1.0e-7
        z = [B[i] * ((t < 2) & (u < 2)) + D[i] * ((t < 2) ^ (u < 2)) for A, B, D, L in self.tb]
        return np.column_stack([a] + [f * t0 * u0 for f in z])

    def offvals(self, t, u, v):
        return sum(self.vals(*a) for a in ((t, u, v), (u, v, t), (v, t, u))) / 3.0


def onedom(i, j, X):
    A = 64 - 4 * (i * i + j * j)
    return min(X, ceil(1.0e6 * (np.sqrt((i * j) ** 2 + 4 * A) - i * j) * 0.25) * 1.0e-6)


def dom(X, c=1.8, p=5):
    q = np.nextafter(2.0, 1.0)
    z = list(combinations_with_replacement([-2.0, -1.0, 0.0, 1.0], 3))
    yield [([a], [b], [d]) for a, b, d in z + [(-2.0, -2.0, 2.0)]], ()
    H = np.linspace(2, X, p + 1)
    z = [
        ([a], [b], y)
        for a, b in combinations_with_replacement([-2.0, -1.0, 0.0, 1.0], 2)
        for y in [(c, q), *zip(H, H[1:])]
        if y[0] <= onedom(a, b, X) + 1.0e-9
    ]
    yield (
        [
            (a, b, (u, min(v, onedom(a[0], b[0], X))))
            for a, b, (u, v) in z
            if min(v, onedom(a[0], b[0], X)) > u + 1.0e-8
        ],
        (2,),
    )
    y = [(c, q), *zip(H, H[1:])]
    yield (
        [
            ([v], a, b)
            for v in (-2.0, -1.0, 0.0, 1.0)
            for a, b in combinations_with_replacement(y, 2)
            if (a[0] + b[0]) ** 2 <= 32 - 8 * v + 1.0e-8
        ],
        (1, 2),
    )
    yield list(combinations_with_replacement([(c, q), (2, 6 - 2 * c)], 3)), (0, 1, 2)


def control(x, p):
    n = x.k + x.L
    W, A = co.mesh(n, 1)
    Z = [np.zeros(1), W.ravel()]
    rows = []
    for boxes, ids in dom(x.X, x.c, p):
        grids = [
            np.array([v[0] + (v[-1] - v[0]) * Z[int(i in ids)] for v in group])
            for i, group in enumerate(zip(*boxes))
        ]
        g = np.broadcast_arrays(
            grids[0][:, :, None, None], grids[1][:, None, :, None], grids[2][:, None, None, :]
        )
        t = x.offvals(*[r.ravel() for r in g]).reshape(g[0].shape + (-1,))
        for i in ids:
            t = np.moveaxis(np.tensordot(A, t, axes=(1, i + 1)), 0, i + 1)
        w = t.reshape(-1, t.shape[-1])
        o = np.ones(t.shape[:-1], dtype=bool)
        for i in ids:
            sl = [slice(None)] * 4
            sl[i + 1] = slice(1, n)
            o[tuple(sl)] = False
        rows.append((w, o.ravel()))
    off = np.vstack([w for w, y in rows])
    off[np.abs(off) < 2e-13] = 0
    return off, np.where(np.concatenate([y for w, y in rows]))[0]


def dcont(x, l=6):
    k = max(22, 2 * (x.k + x.L))
    y = np.linspace(2, x.X, l + 1)
    r = np.array([(x.c, np.nextafter(2.0, 1.0)), *zip(y, y[1:])])
    w, A = co.mesh(k, 1)
    t = r[:, :1] + (r[:, 1:] - r[:, :1]) * w
    di = x.diagvals(t.ravel()).reshape(t.shape + (-1,))
    z = np.einsum("ij,kjd->kid", A, di, optimize=True)
    return np.vstack([x.diagvals(np.arange(-2, 2, dtype=float)), z.reshape(-1, z.shape[-1])])


def fit(X, H, U, V, L, mode=0, k=4, l=5, b=1, p=5, tol=5.0e-8, reg=0.00001, pr=1):
    t0 = time.time()
    x = Two(1.8, X, k, l, b, fac=(-2, -1, 0, 1))
    x.prog(mode, U, V, H, L, slack=max(7.0e-8, tol * 2))
    x.con.extend([x.lam[0] >= 0, cp.max(cp.abs(x.var)) <= 50])
    off, idx = control(x, p)
    dv = dcont(x)
    sel = idx
    if pr >= 2:
        print(off.shape, len(idx), dv.shape, round(time.time() - t0, 2), flush=True)
    x.obj = cp.Minimize(x.cost + reg * cp.sum_squares(x.var))
    for it in range(25):
        cons = x.con + [
            sparse.csr_matrix(off[sel]) @ x.offvar <= -tol,
            sparse.csr_matrix(dv[:, :-1]) @ x.var + dv[:, -1] <= -max(1.0e-5, tol),
        ]
        prob = cp.Problem(x.obj, cons)
        try:
            v = prob.solve(
                solver="CLARABEL",
                max_threads=1,
                direct_solve_method="faer",
                static_regularization_constant=1.0e-10,
                tol_gap_abs=1.0e-8,
                tol_gap_rel=1.0e-8,
                tol_feas=1.0e-9,
            )
        except Exception as e:
            print("error", e)
            return
        if x.theta.value is None:
            print("no solution", prob.status)
            return
        err = off @ x.offvar.value
        if pr >= 2:
            print(
                it,
                len(sel),
                round(v, 5),
                round(x.cost.value, 5),
                round(err.max(), 9),
                sum(err > 0),
                round(time.time() - t0, 2),
                flush=True,
            )
        ids = np.argsort(-err)[:150]
        add = np.setdiff1d(ids[err[ids] > -tol * 0.3], sel)
        if err.max() < -tol * 0.1 or not len(add):
            break
        sel = np.union1d(
            idx if (it < 7 and len(add) > 90) or (U == 3300 and H == 0) else sel,
            np.r_[sel[err[sel] > -tol * 8], add],
        )
    if pr:
        print(
            "orders",
            X,
            H,
            U,
            V,
            L,
            mode,
            round(x.cost.value, 5),
            "off",
            round(err.max(), 9),
            "diag",
            round((dv[:, :-1] @ x.var.value + dv[:, -1]).max(), 9),
            "rate",
            np.round(x.theta.value, 6),
            np.round(x.hv.value, 6),
            round(x.lam.value[0] * 4320, 4),
            "time",
            round(time.time() - t0, 2),
            flush=True,
        )
    return x


def tryfit(params, k=4, l=5, b=1, p=5, tol=10):
    Z, H, U, V, L, mode = params
    x = fit(Z * 0.01, H, U, V, L, mode, k=k, l=l, b=b, p=p, tol=tol * 1.0e-9, pr=2)
    if x is None:
        return
    h = x.hv.value
    print(
        "fit cost",
        x.cost.value,
        "sum",
        h.sum(),
        x.theta.value,
        "max",
        abs(x.var.value).max(),
        "eig",
        min(np.linalg.eigvalsh(z.value)[0] for z in x.Mat),
        flush=True,
    )
    x.h = x.hv
    unit = 10**14

    def ints(t):
        return np.rint(unit * t).astype("int64").tolist()

    row = dict(
        parameters=[*params, k, l, b, p, tol],
        denominator=unit,
        h=ints(h),
        lam=ints(x.lam.value),
        theta=ints(x.theta.value),
        matrices=[ints(M.value) for M in x.Mat],
    )
    return row


if __name__ == "__main__":
    dataset = json.loads((root / "kernels.json").read_text())
    for i in map(int, sys.argv[1:] or [0]):
        given = dataset[i]
        p = list(map(int, given["fit"].split("_")))
        row = tryfit(p[:6], *p[6:])
        if not row:
            raise RuntimeError("Search failed")
        row.update(parameters=given["parameters"], fit=given["fit"])
        print("Reproduced row", i, row == given, flush=True)
