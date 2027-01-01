"""Numerical supports for tests of angular four-point bounds.

Optimize the three-point relaxation first.  All orbits are on distinct
vertices, and store their total probability.  The estimates acquired by
linearization are used only to choose the support of a subsequent test.
"""

import json
import os
from pathlib import Path
import sys
import time
from itertools import combinations_with_replacement
import clarabel as cl
import numpy as np
from scipy import sparse
from scipy.optimize import minimize


def g(t, d, n=16):
    t = np.asarray(t)
    h = [np.ones_like(t), t]
    for j in range(1, d):
        h.append(((2 * j + n - 2) * t * h[j] - j * h[j - 1]) / (j + n - 2))
    return np.array(h[: d + 1])


def dg(t, d, n=16):
    j = np.arange(1, d + 1)
    return (j * (j + n - 2) / (n - 1)).reshape((-1,) + (1,) * np.ndim(t)) * g(t, d - 1, n + 2)


def smat(r, c, v, shape):
    return sparse.csc_matrix((np.broadcast_to(v, len(r)), (r, c)), shape=shape)


def ix(i, j):
    k = np.maximum(i, j)
    return k * (k + 1) // 2 + np.minimum(i, j)


def off(i, j):
    return np.where(i == j, 1.0, 2**-0.5)


def settings():
    par = cl.DefaultSettings()
    par.verbose = bool(os.getenv("VERBOSE"))
    par.max_threads = 1
    par.tol_gap_abs = par.tol_gap_rel = par.tol_feas = float(os.getenv("TOL", "4e-9"))
    par.max_iter = 200
    par.chordal_decomposition_enable = False
    par.static_regularization_constant = float(os.getenv("REG", "1.e-10"))
    return par


class Tri:
    def __init__(self, t, d=18, e=12, threshold=0.995):
        t = np.array(t)
        self.t = t
        m = len(t)
        self.d, self.e = d, e
        V = np.array(list(combinations_with_replacement(range(m), 3)))
        W = t[V]
        x = np.roll(W, -1, axis=1)
        y = np.roll(W, 1, axis=1)
        u = (W - x * y) / np.sqrt((1 - x * x) * (1 - y * y))
        V = V[np.max(abs(u), axis=1) < threshold]
        self.V = V
        self.i = i = V.ravel()
        self.j = j = np.roll(V, -1, axis=1).ravel()
        self.k = k = np.roll(V, 1, axis=1).ravel()
        x = t[j]
        y = t[k]
        z = t[i]
        self.r = np.sqrt((1 - x * x) * (1 - y * y))
        self.u = (z - x * y) / self.r
        self.lo = smat(i, np.arange(len(V)).repeat(3), 1 / 3, (m, len(V)))
        self.H = g(self.u, e, 15)
        self.Y = g(t, d)[1:]
        self.id = ix(np.arange(m), np.arange(m))
        self.pair = ix(j, k)
        self.off = off(j, k) / 3
        self.scal = 6000.0
        self.pfac = (1 / np.maximum(np.max(abs(self.Y), axis=1) * self.scal, 1.0)) ** 0.35
        self.tfac = (1 / np.maximum(self.scal * 0.4 ** np.arange(e + 1), 1.0)) ** 0.35
        self.idx = np.arange(len(V)).repeat(3)
        self.form()

    def form(self):
        m = len(self.t)
        n = m * (m + 1) // 2
        s = len(self.V)
        self.nt = n
        b = sparse.csc_matrix(self.pfac[:, None] * (self.scal * self.Y))
        W = smat(
            np.tile(self.pair, self.e + 1) + np.arange(self.e + 1).repeat(len(self.i)) * n,
            np.tile(self.idx, self.e + 1),
            (self.scal * self.H * self.off * self.tfac[:, None]).ravel(),
            (n * (self.e + 1), s),
        )
        self.D = smat(
            (self.id + np.arange(self.e + 1)[:, None] * n).ravel(),
            np.tile(np.arange(m), self.e + 1),
            self.tfac.repeat(m),
            (W.shape[0], m),
        )
        A = sparse.bmat([[b, None], [None, W]], format="csc")
        self.F = A
        self.dv = sparse.vstack(
            (
                sparse.csc_matrix((self.d, s + m)),
                sparse.hstack((self.D, sparse.csc_matrix(W.shape))),
            )
        ).tocsc()
        self.init = sparse.vstack(
            (
                sparse.hstack((sparse.eye(m), -self.lo)),
                sparse.csc_matrix(np.r_[np.ones(m), np.zeros(s)][None]),
                -sparse.eye(m + s),
            )
        ).tocsc()
        self.h = np.r_[np.zeros(m), 1.0, np.zeros(m + s)]
        self.cones = [
            cl.ZeroConeT(m + 1),
            cl.NonnegativeConeT(m + s),
            cl.NonnegativeConeT(self.d),
        ] + [cl.PSDTriangleConeT(m)] * (self.e + 1)

    def at(self, N, P):
        m = len(self.t)
        L = self.scal
        h = L / (N - 2)
        dh = 1 / (1 + h / L) ** 2
        B = np.r_[self.pfac * (L / (N - 1)), np.zeros(self.D.shape[0])]
        col = np.r_[self.pfac * dh, self.D @ P]
        A = sparse.bmat(
            [[self.init, None], [-self.F - h * self.dv, -sparse.csc_matrix(col[:, None])]],
            format="csc",
        )
        b = np.r_[self.h, B]
        c = np.r_[np.zeros(self.F.shape[1]), 1.0]
        r = cl.DefaultSolver(
            sparse.csc_matrix((len(c), len(c))), c, A, b, self.cones, settings()
        ).solve()
        if not np.isfinite(r.obj_val):
            raise ArithmeticError(r.status)
        Z = np.array(r.z[len(self.h) :])
        x = np.array(r.x)
        self.P = x[:m]
        self.T = x[m:-1]
        self.N = 2 + L / (h + x[-1])
        self.Z = Z
        self.slope = Z @ np.r_[self.pfac * dh, self.D @ self.P]
        return self.N, self.P

    def solve(self, N=6800.0, P=None, steps=6):
        if P is None:
            P = np.ones(len(self.t)) / len(self.t)
        for it in range(steps):
            n, p = self.at(N, P)
            if (abs(n - N) < 2e-5 and abs(self.slope - 1) < 1e-5) or n < 40:
                break
            N = n
            P = p.clip(0.0) + 1.0e-8
            P /= P.sum()
        return n

    def grad(self):
        # Gradient of optimum N, holding fixed the set of triples.
        m = len(self.t)
        n = self.nt
        a = self.Z[: self.d] * self.pfac
        z = self.Z[self.d :].reshape(self.e + 1, n) * self.tfac[:, None]
        f = (a @ dg(self.t, self.d)) * self.P
        U = np.sum(z[1:, self.pair] * dg(self.u, self.e, 15), axis=0) * self.off * self.T[self.idx]
        x = self.t[self.j]
        y = self.t[self.k]
        f += np.bincount(self.i, U / self.r, minlength=m)
        f += np.bincount(self.j, U * (x * self.u / (1 - x * x) - y / self.r), minlength=m)
        f += np.bincount(self.k, U * (y * self.u / (1 - y * y) - x / self.r), minlength=m)
        return f * (self.N - 2) ** 2 / self.slope


def probe(t, **kw):
    r = Tri(t, **kw)
    n = r.solve()
    print("Probe", ("%.7f" % n), list(np.round(t, 6)), r.P.round(5), flush=True)
    return r


seed = {
    5: [0.5, 0.20, -0.08, -0.355, -0.612],
    6: [0.5, 0.2, -0.08, -0.2, -0.355, -0.612],
    7: [0.5, 0.21, 0.15, -0.08, -0.2, -0.355, -0.612],
    8: [0.5, 0.21, 0.15, -0.08, -0.2, -0.355, -0.59, -0.76],
    15: [0.5, 0.196, -0.093, -0.357, -0.619],
    16: [0.5, 0.2, 0.125, -0.09, -0.36, -0.612],
    26: [0.5, 0.2, -0.08, -0.36, -0.595, -0.72],
    17: [0.5, 0.21, -0.08, -0.2, -0.355, -0.59, -0.74],
    27: [0.5, 0.205, 0.135, -0.08, -0.36, -0.59, -0.79],
    18: [0.5, 0.21, 0.15, -0.08, -0.21, -0.361, -0.592, -0.95],
}


def optimize(t, tweak=0.068):
    t = np.array(t)
    state = [6800.0, None, 0.0, None, 0]

    def f(u):
        q = Tri(np.r_[t[0], u])
        n = q.solve(*state[:2], steps=4)
        state[:2] = n, q.P
        if n > state[2]:
            state[2:4] = n, q.t
            print(state[4], n, q.t.round(9).tolist(), q.P.round(6).tolist(), flush=True)
        state[4] += 1
        return -n / 6500, -q.grad()[1:] / 6500

    bounds = [(max(-0.991, x - tweak), min(0.49995, x + tweak)) for x in t[1:]]
    m = minimize(
        f,
        t[1:],
        jac=True,
        method="L-BFGS-B",
        bounds=bounds,
        options={"maxiter": 80, "ftol": 8e-9, "maxls": 16, "maxcor": 8},
    )
    v = state[3]
    r = Tri(v, d=24, e=14)
    n = r.solve()
    print(m.message, "final", n, "levels", v.round(10).tolist(), flush=True)
    return r


if __name__ == "__main__":
    for a in sys.argv[1:]:
        optimize(seed[int(a)])
