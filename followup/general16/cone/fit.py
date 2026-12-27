"""Floating discovery of a projection certificate on a cap of unpaired contacts."""

import os, json, sys
from pathlib import Path
from math import comb
from time import time
from functools import lru_cache
import numpy as np
from numpy.polynomial.chebyshev import chebvander
from scipy import sparse
import cvxpy as cp

home = Path(__file__).resolve().parent
partners = home.parents[1] / "solo16/annulus/partners"

FACES = [-2, -1, 0, 1]


def gang(t, k):
    z = [np.ones_like(t), t]
    for j in range(1, k):
        z.append(((2 * j + 14) * t * z[-1] - j * z[-2]) / (j + 14))
    return np.stack(z, axis=-1)


def terms(t):
    g = t * (t * t - 1) * (t * t - 4)
    return -0.75 * (2.83 - t) * g, 0.75 * t * g, -(3 / 172) * (3 - t) * (40 - t) * g


@lru_cache(None)
def poly(i):
    sys.path.insert(0, str(partners))
    import estimate as e

    f = e.shell() if i == 0 else e.D.reconstruct()[0][0]
    return np.array(
        [
            float(a)
            for a in (
                f + e.Q(375, 360000) * e.D.W + e.Q(62, 432000) * e.R - e.Q(386, 10**7) * e.F
            ).coeffs()
        ]
    )


def pp(t, i):
    if i == 2:
        return np.zeros_like(t)
    return np.where(t > 1.01, np.polynomial.polynomial.polyval(-t, poly(i)), 0)


class Kernel:
    def __init__(self, c, X, k, L, extra=(), sc=2.5):
        self.c = c
        self.X = X
        self.k = k
        self.L = L
        self.extra = list(extra)
        self.dim = k + 1 + len(extra)
        self.sc = sc
        self.ri, self.ci = np.triu_indices(self.dim)
        self.count = len(self.ri)
        self.total = 1 + self.dim + self.count * (L + 1)

    def basis(self, t):
        a = chebvander((2 * t - self.c - self.X) / (self.X - self.c), self.k)
        a[t < 1.01] = 0
        b = [0.1, 0.05, 0.05, 0.05]
        if self.extra:
            a = np.column_stack([a] + [(t == x) * b[x + 2] for x in self.extra])
        return a

    def fields(self, t, u, v):
        # t,u center sides; v third
        a = self.basis(t)
        b = self.basis(u)
        C = a[:, self.ri] * b[:, self.ci] + a[:, self.ci] * b[:, self.ri]
        C[:, self.ri == self.ci] *= 0.5
        P = (-v - t * u / 4) / self.sc
        Q = (4 - t * t / 4) * (4 - u * u / 4) / self.sc**2
        f = [np.ones(len(t)), P]
        for j in range(1, self.L):
            f.append(((2 * j + 13) * P * f[-1] - j * Q * f[-2]) / (j + 13))
        out = np.concatenate([C * q[:, None] for q in f], axis=1)
        return out

    def diag(self, t):
        return np.column_stack(
            (np.zeros(len(t)), 2 * self.basis(t), self.fields(t, t, np.full(len(t), -4.0)))
        )

    def prog(self, U, de, H, i=0, tol=1.0e-7, hh=0.04, mdeg=7, reg=1.0e-7):
        self.mdeg = mdeg
        self.i = i
        n = 4320 - de
        self.Mat = [
            cp.Variable((self.dim + (j == 0),) * 2, symmetric=True) for j in range(self.L + 1)
        ]
        M = self.Mat
        F = [M[0][1:, 1:], *M[1:]]
        h = cp.Variable(3, nonneg=True)
        lam = cp.Variable(mdeg + 1, nonneg=True)
        blocks = cp.hstack([A[self.ri, self.ci] for A in F])
        yn = cp.hstack((M[0][0, 0], M[0][0, 1:], blocks))
        self.var = cp.hstack((h, lam, yn))
        endpoint = cp.Variable()
        cost = cp.sum(lam[1:]) + yn[0] - h @ np.array([631.8, 2160, 19440 / 43])
        constr = [B >> tol * np.eye(B.shape[0]) for B in M]
        if i == 2:
            constr += [cp.sum(h) == hh]
            cost += (U - 1) * lam[0] - h[0] * H
        else:
            low, high = (U, 4320) if i == 0 else (165, U)
            s = [625, 33.65][i]
            constr += [cp.sum(h) <= hh] + [
                endpoint >= (v - 1) * lam[0] + (s - 3900 * h[0] * H) / v for v in (low, high)
            ]
            cost += (
                endpoint
                + [1.087, 2.60][i]
                + 0.725
                + 0.031
                + 0.0000386 * (0.35 * 4320 + 198)
                - 3
                - 0.62 * 19440 / 43 / 4320
            )
        self.A = constr
        self.obj = cp.Minimize(
            float(os.getenv("OBJ", "1")) * (cost + reg * sum(cp.trace(B) for B in M))
        )
        self.offvar = blocks
        self.cost = cost
        self.h = h
        self.lam = lam

    def diagco(self, t):
        g = gang(-t / 4, self.mdeg)
        g[:, 0] = -1
        return np.column_stack((np.array(terms(t)).T, g, self.diag(t))), pp(t, self.i)


@lru_cache(None)
def mesh(n, d):
    y = (1 - np.cos(np.pi * np.arange(n + 1) / n)) / 2
    z = np.array([comb(n, i) * y**i * (1 - y) ** (n - i) for i in range(n + 1)]).T
    P = np.linalg.inv(z)
    return (np.arange(d)[:, None] + y) / d, P


def offdata(K, split=4, tail=1):
    c = K.c
    X = K.X
    z, W = mesh(K.k + K.L, split)
    zz = c + (X - c) * z
    vals = []
    for v in FACES:
        a, b = np.triu_indices(split)
        ok = (zz[a, 0] + zz[b, 0]) ** 2 <= 32 - 8 * v + 1.0e-10
        a = a[ok]
        b = b[ok]
        t, u = np.broadcast_arrays(zz[a, :, None], zz[b, None, :])
        V = K.fields(t.ravel(), u.ravel(), np.full(t.size, v)).reshape(t.shape + (-1,))
        Z = np.einsum("ai,bj,nijk->nabk", W, W, V, optimize=True)
        vals.append(Z.reshape(-1, Z.shape[-1]))
    z, W = mesh(K.k + K.L, tail)
    y, U = mesh(K.L, tail)
    a, b, w = np.mgrid[:tail, :tail, :tail].reshape(3, -1)
    ok = (a + b + w <= tail) & (a <= b)
    a = a[ok]
    b = b[ok]
    w = w[ok]
    t, u, v = np.broadcast_arrays(z[a, :, None, None], z[b, None, :, None], y[w, None, None, :])
    V = K.fields(*[c + (6 - 3 * c) * j.ravel() for j in (t, u, v)]).reshape(t.shape + (-1,))
    Z = np.einsum("ai,bj,ck,nijkd->nabcd", W, W, U, V, optimize=True)
    vals.append(Z.reshape(-1, Z.shape[-1]))
    return np.vstack(vals)


def diagdata(K, split=8):
    z, W = mesh(22, split)
    t = K.c + (K.X - K.c) * z
    D, b = K.diagco(t.ravel())
    C = np.einsum(
        "ij,kjd->kid", W, np.column_stack([D, b]).reshape(split, W.shape[0], -1), optimize=True
    )
    A, b = K.diagco(np.array(FACES, dtype=float))
    V = np.vstack([np.column_stack([A, b]), C.reshape(-1, C.shape[-1])])
    return V[:, :-1], V[:, -1]


def fit(c, X, H, U=4320, i=0, k=4, L=4, d=4, a=1, N=8, pr=1, tol=2e-7, hh=0.00806):
    os.environ.setdefault("OBJ", ".1")
    K = Kernel(c, X, k, L)
    K.prog(U, 0, H, i, tol=tol, hh=hh if i != 2 else 0.01)
    di, b = diagdata(K, N)
    off = offdata(K, d, a)
    # Start with endpoints of subdivision intervals.
    idx = np.arange(len(di))
    T = list(np.where((idx < 4) | ((idx - 4) % 23 == 0) | ((idx - 4) % 23 == 22))[0])
    idx = np.arange(len(off))
    m = k + L + 1
    Y = list(
        np.where(
            ((idx % m == 0) | (idx % m == m - 1))
            & (((idx // m) % m == 0) | ((idx // m) % m == m - 1))
        )[0][:: max(1, d * d // 20)]
    )
    s = np.maximum(1, np.linalg.norm(di, axis=1) ** float(os.getenv("DI", "0")))
    r = np.maximum(0.01, np.linalg.norm(off, axis=1) ** float(os.getenv("OF", "0")))
    lam = K.lam
    start = time()
    for it in range(32):
        C = [
            sparse.csr_matrix(di[T] / s[T, None]) @ K.var <= (-b[T] - tol) / s[T],
            sparse.csr_matrix(off[Y] / r[Y, None]) @ K.offvar <= -tol / r[Y],
        ]
        prob = cp.Problem(K.obj, K.A + C)
        try:
            prob.solve(
                solver="CLARABEL",
                tol_gap_abs=1.0e-8,
                tol_gap_rel=1.0e-8,
                tol_feas=1.0e-9,
                max_threads=1,
                static_regularization_constant=float(os.getenv("REG", "1e-10")),
                dynamic_regularization_delta=1.0e-10,
                dynamic_regularization_eps=1.0e-16,
                max_iter=90,
                direct_solve_method="faer",
            )
        except Exception as e:
            if pr:
                print("solver error", e, flush=True)
            return
        if K.cost.value is None:
            if pr:
                print("status", prob.status)
            return
        dd = di @ K.var.value + b
        od = off @ K.offvar.value
        eig = min(np.linalg.eigvalsh(z.value)[0] for z in K.Mat)
        if pr == 2:
            print(
                it,
                len(T),
                len(Y),
                prob.status,
                round(K.cost.value, 6),
                "max",
                round(dd.max(), 9),
                round(od.max(), 9),
                "eig",
                round(eig, 9),
                round(time() - start, 2),
                flush=True,
            )
        if max(dd.max(), od.max(), -eig) < -tol * 0.015:
            break
        for ids, errors, nadd in [(T, dd, 16), (Y, od, 45)]:
            avail = np.argsort(-errors)
            add = [j for j in avail if errors[j] > -tol * 0.5 and j not in ids][:nadd]
            ids.extend(add)
        if max(dd.max(), od.max()) <= 0:
            break
    print(
        "fit",
        c,
        X,
        H,
        U,
        i,
        k,
        L,
        d,
        a,
        "cost",
        round(K.cost.value, 6),
        K.h.value.round(6),
        round(K.lam.value[0] * 4320, 5),
        "max",
        round(dd.max(), 9),
        round(od.max(), 9),
        "eig",
        round(eig, 9),
        "it",
        it,
        round(time() - start, 2),
        flush=True,
    )
    return K


def export(K, parameters):
    unit = 10**12

    def ints(x):
        return np.rint(unit * x).astype("int64").tolist()

    return dict(
        parameters=parameters,
        denominator=unit,
        h=ints(K.h.value),
        lam=ints(K.lam.value),
        matrices=[ints(M.value) for M in K.Mat],
    )


def produce(cut, X, H, i, k=4, L=4, d=6, tol=30, U=2300):
    K = fit(cut / 1000, X / 100, H, U=U, i=i, k=k, L=L, d=d, pr=2, tol=tol * 1e-9)
    assert K
    return export(K, [cut, X, H, i, k, L, d, tol, U])


if __name__ == "__main__":
    target = Path(sys.argv[1])
    record = produce(*map(int, sys.argv[2:]))
    target.write_text(json.dumps(record) + "\n")
