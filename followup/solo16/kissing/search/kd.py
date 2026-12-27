"""Continuous test for lattice kissing numbers. Use a=half raw product in [-1,1].
The symbol 2 in grid rows is a tagged contact a=1; the ordinary value 1 is its limit."""

import numpy as np
from itertools import product, combinations_with_replacement
from numpy.polynomial.chebyshev import chebvander
import cvxpy as cp
import sys, time


def actual(x):
    return np.where(abs(x) > 1.5, np.sign(x), x)


def poly(d, k, x):
    a = x * 0.0 + 1
    b = x
    if not k:
        return a
    for i in range(1, k):
        a, b = b, ((2 * i + d - 2) * x * b - i * a) / (i + d - 2)
    return b


def Kproj(x, y, z, J):
    # x=half product, cos=x/2
    t = z * 0.5 - 0.25 * x * y
    u = (1 - 0.25 * x * x) * (1 - 0.25 * y * y)
    p = [t * 0 + 1, t]
    for j in range(1, J):
        p.append(((2 * j + 13) * t * p[-1] - j * u * p[-2]) / (j + 13))
    return p


def grid(r=6, edge=1.0):
    s = r * edge
    pts = set(j / r for j in range(int(s) + 1))
    pts.update([0.0, 0.5, edge])
    pts = sorted(pts)
    # type 0 general, type 1 contact orbit, type 2 two contacts, type 3 a=0, b=1.
    v = [(0, a, b, c) for a, b, c in combinations_with_replacement(pts, 3)]
    v.extend(
        (0, a, b, -c)
        for a, b, c in combinations_with_replacement(pts, 3)
        if a > 0 and a + b + c < 2.00000000001
    )
    v.extend(
        (1, a, b, 0.0) for a, b in combinations_with_replacement(pts, 2) if a + b <= edge + 1e-10
    )
    v.extend((2, a, 0.0, 0.0) for a in pts if a >= 1 - edge - 1.0e-10 and a <= 0.5 + 1.0e-10)
    v.append((3, 0.0, 0.0, 0.0))
    return np.array(v)


class Kernel:
    def __init__(self, r=3, n=2161, exact=True, basis=None):
        self.n = n
        self.r = r
        self.exact = exact
        self.dims = (
            ([r + 1, r, r + 2, r, r + 1] if exact else [r + 1, r, r + 2, r, r + 2])
            if basis is None
            else list(basis)
        )
        self.J = len(self.dims) - 1
        self.h = 3 if exact else 7
        self.nv = sum(m * m for m in self.dims) + self.h
        self.d = max(2 * max(self.dims) + 1, 2 * r + 4)
        self.norm = np.ones(self.nv)
        self.norm[-self.h :] = 100
        self.center = (
            self.phi0(np.array([0.0, 0.5, 2.0])).T @ np.array([855.0, 1024.0, 280.0]) / 2159
        )
        self.fr4 = self.ev4()
        self.q = np.zeros(self.nv)
        c = np.array([2.0])
        # q=F(G,G,-G)+(diag(G)+q)/(N-2)
        self.q = ((n - 2) * self.F(c, c, -c)[0] + self.diag(c)[0]) / (n - 3)
        self.C0 = self.orbit(grid(2))

    def phi0(self, x):
        c = chebvander(actual(x), 2 * (self.dims[0] - 1))[:, 2::2]
        return np.c_[c, abs(x) > 1.5]

    def ev4(self):
        c = chebvander(np.array([0.0, 0.5]), 2 * (self.dims[4] - 1))[:, ::2]
        return 4 * c[1] - 3 * c[0]

    def phi(self, j, x):
        m = self.dims[j]
        b = abs(x) > 1.5
        if j == 0:
            return self.phi0(x) - self.center
        if j % 2:
            return chebvander(x.clip(-1, 1), 2 * m - 1)[:, 1::2] * (~b[:, None])
        if j == 4 and self.exact:
            h = chebvander(x.clip(-1, 1), 2 * m - 2)[:, ::2]
            h[b] = self.fr4
            return h
        return np.c_[chebvander(actual(x), 2 * m - 4)[:, ::2], b]

    def K(self, a, b, c):
        P = Kproj(actual(a), actual(b), actual(c), self.J)
        pieces = []
        for j in range(self.J + 1):
            m = self.dims[j]
            A = self.phi(j, a)
            B = self.phi(j, b)
            M = (A[:, :, None] * B[:, None, :]) * P[j][:, None, None]
            pieces.append(M.reshape((-1, m * m)))
        return np.hstack(pieces + [np.zeros((len(a), self.h))])

    def F(self, a, b, c):
        return (self.K(a, b, c) + self.K(a, c, b) + self.K(b, c, a)) / 3

    def diag(self, a):
        # K(a,a,4) requires residual cosine z=1, directly use (1-a^2/4)^j
        t = 1 - 0.25 * actual(a) ** 2
        pieces = []
        for j in range(self.J + 1):
            A = self.phi(j, a)
            m = self.dims[j]
            M = (A[:, :, None] * A[:, None, :]) * t[:, None, None] ** j
            pieces.append(M.reshape((-1, m * m)))
        h = np.array(
            [poly(16, i, actual(a) / 2.0) + 1 / (self.n - 1) for i in range(2, 2 * self.h + 1, 2)]
        ).T
        return np.hstack(pieces + [h]) + (abs(a) > 1.5)[:, None] * self.q

    def C(self, a, b, c):
        return self.F(a, b, c) + (self.diag(a) + self.diag(b) + self.diag(c)) / (3 * (self.n - 2))

    def orbit(self, v):
        out = np.empty((len(v), self.nv))
        for j in range(4):
            mask = v[:, 0] == j
            if not np.any(mask):
                continue
            a, b, c = v[mask, 1:].T
            tag = np.full(len(a), 2.0)
            if j == 0:
                out[mask] = self.C(a, b, c)
            if j == 1:
                w = np.minimum(1.0, a + b)
                out[mask] = (self.C(tag, a, -b) + self.C(tag, a, w) + self.C(tag, b, w)) / 3
            if j == 2:
                b = 1.0 - a
                out[mask] = (
                    self.C(tag, a, -b) + 0.5 * (self.C(tag, a, tag) + self.C(tag, b, tag))
                ) / 2
            if j == 3:
                out[mask] = (self.C(tag, tag, tag) + 3 * self.C(tag, tag, a)) / 4
        return out * self.norm

    def optimize(self, v, A=None, solver="CLARABEL", show=False, reg=1.0e-10, require=True):
        if A is None:
            A = self.orbit(v)
        # fixed trace, maximize minimum slack. Be reasonably interior optionally.
        X = [cp.Variable((m, m), symmetric=True) for m in self.dims]
        y = cp.Variable(self.h)
        t = cp.Variable()
        Z = cp.hstack([cp.reshape(F, (m * m,), order="C") for m, F in zip(self.dims, X)] + [y])
        cons = [F >> reg * np.eye(m) for F, m in zip(X, self.dims)] + [y >= reg]
        cons.append(sum(cp.trace(M) for M in X) + cp.sum(y) == 1)
        if require:
            cons.append((self.q * self.norm) @ Z >= reg)
        cons.append((A * 1.0e4) @ Z <= -t)
        problem = cp.Problem(cp.Maximize(t), cons)
        problem.solve(
            solver=solver,
            verbose=show,
            tol_gap_abs=1.0e-9,
            tol_gap_rel=1.0e-9,
            tol_feas=1.0e-10,
            max_iter=500,
        )
        if Z.value is None:
            raise ValueError(problem.status)
        z = Z.value
        if show:
            print("q", self.q @ (self.norm * z), "scalar", y.value)
            for M in X:
                print(np.linalg.eigvalsh(M.value))
        return t.value, z, cons[-1].dual_value


if __name__ == "__main__":
    r, k, n = map(int, sys.argv[1:4])
    e = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
    T = Kernel(r, n, True)
    v = grid(k, e)
    M = T.orbit(v)
    t, z, a = T.optimize(v, M, show=False)
    print(
        r,
        k,
        n,
        e,
        "grid",
        len(v),
        "bound",
        t,
        "worst",
        max(M @ z) * 1e4,
        "q",
        T.q @ (z * T.norm),
        "norm",
        z[-3:],
        flush=True,
    )
    for j in range(4):
        p = v[:, 0] == j
        print(j, np.max((M @ z)[p]), "active", sum(a[p] > 1.0e-7), "max", np.argmax((M @ z)[p]))
    np.savez("kd%d-%d-%d-%.3f.npz" % (r, k, n, e), z=z, v=v, a=a)
