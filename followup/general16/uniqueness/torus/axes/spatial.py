"""Projection-sensitive Gaussian pair kernels. Numerical diagnostics."""

import argparse
from time import perf_counter
import numpy as np
from scipy.special import comb
from scipy.optimize import linprog
from directions import lag, G, scale, seq


def transform(d):
    # Dimensionless variables. The Gaussian is exp(-x/2) for x=squared norm.
    # Columns: 1, p^2+q^2, p^2 q^2, a p q, a^2, p and q are axis products.
    m = d + 1
    v = comb(np.arange(m) + 7, 7)
    D = np.eye(m) + 2 * np.triu(v[:, None] / v[None, :], 1)
    D2 = D @ D
    D3 = D2 @ D
    D4 = D3 @ D
    I = np.eye(m)
    O = np.zeros_like(I)
    w = np.block(
        [
            [I, 2 * D, D2, O, O],
            [O, -D2, -D3, O, O],
            [O, O, D4, O, O],
            [O, O, -4 * D3, -D2, O],
            [O, O, 2 * D2, D, I],
        ]
    )
    return w * np.tile((-1.0) ** np.arange(m), 5)


def tables(d):
    mat = transform(d)
    m = d + 1
    assert abs(mat @ mat - np.eye(len(mat))).max() < 1e-8
    mask = np.array([i <= d - h for h in (0, 1, 2, 1, 0) for i in range(m)])
    v = np.repeat([1, 0.2, 0.04, 1.0, 6.0], m)
    # parametrize by spectral coefficients
    sp = np.diag(v)[:, mask]
    return sp, mat @ sp


def coeff(d, t, M):
    h = lag(t, d)
    return np.einsum("ni,kij->nkj", h, M.reshape((5, d + 1, -1)), optimize=True)


def combine(coef, z, b, c):
    # z=axis cosine, b=(p+q)^2, c=(p-q)^2
    return (
        coef[:, 0]
        + z[:, None] ** 2 * coef[:, 4]
        + ((b + c) * 0.5)[:, None] * coef[:, 1]
        + ((b - c) ** 2 / 16)[:, None] * coef[:, 2]
        + (z * (b - c) * 0.25)[:, None] * coef[:, 3]
    )


class Program:
    def __init__(self, d=11, a=4.0, q=16, rat=1.0, pure=True):
        self.d, self.a, self.q = d, a, q
        self.sp, self.ph = tables(d)
        self.n = self.sp.shape[1]
        self.top = 5 * d + 60
        f, g = self.spectral([0.0]), self.physical([0.0])
        self.obj = np.r_[0.5 * (g[0, 0] + g[0, 4]), np.ones(q + 1)]
        self.diag = self.obj.copy()
        self.eq = (
            1e4
            * np.r_[
                rat * (np.pi / a) ** 8 / 64 * (f[0, 0] + f[0, 4] / 16), 1, np.zeros(q)
            ]
        )
        self.bounds = (
            [(-50.0, 50.0)] * self.n
            + [(0.0, 0.0 if pure else None)]
            + [(0.0, None)] * q
        )
        self.mat = None

    def spectral(self, s):
        return coeff(self.d, s, self.sp)

    def physical(self, s):
        return coeff(self.d, s, self.ph)

    def fc(self, s):
        f = self.spectral(s)
        a, b, c, d, e = f.transpose(1, 0, 2)
        x = np.asarray(s)[:, None]
        return (
            e,
            x * d + 2 * e,
            a + e / 15,
            x * b - e / 15,
            x * x * c + x * d + 16 * e / 15,
        )

    def shared(self, z):
        x = 4 * self.a * (1 - z)
        m = combine(self.physical(x), z, np.zeros_like(x), x * x / (2 * self.a))
        return scale(np.column_stack([np.exp(-0.5 * x[:, None]) * m, G(z, self.q)]))

    def dis(self, x, z, b, c):
        return scale(combine(self.physical(x), z, 2 * self.a * b, 2 * self.a * c))

    def add(self, rows):
        rows = np.pad(rows, ((0, 0), (0, len(self.obj) - rows.shape[1])))
        self.mat = rows if self.mat is None else np.vstack([self.mat, rows])

    def initial(self):
        n = max(90, self.d * 6)
        f = seq(0, self.top, n)
        a, b, c, d, e = self.fc(f)
        self.add(scale(np.vstack([-a, -b, -c, -e, -c - 2 * d - e, -c + 2 * d - e])))
        self.add(-self.diag[None, : self.n])
        self.add(self.shared(seq(-1, 0.5, 90)))
        for s in [0.0, 1.0]:
            x = seq(4 * self.a, self.top, n)
            t = x / (2 * self.a)
            h = (t - 2) * 0.5
            z = s * np.minimum(h, 1.0)
            for X, Y in [(0, 0), (1, 0), (0, 1), (1, 1)]:
                # extreme points using only the two independent projection intervals
                U = X * np.minimum((h + z) ** 2, 2 * t * (1 + z))
                V = Y * np.minimum((h - z) ** 2, 2 * t * (1 - z))
                self.add(self.dis(x, z, U, V))

    def separate(self, v, ref):
        n = self.n
        sol = v[:n]
        err = 0.0

        def clip(rows):
            nonlocal err
            a = rows @ v[: rows.shape[1]]
            err = max(err, a.max())
            ix = np.where(a > max(a.max() * 1e-5, 1.5e-10))[0]
            if len(ix):
                # rotate through local maxima to cover different radial intervals
                good = np.where(
                    (a >= np.r_[-1.0, a[:-1]])
                    & (a >= np.r_[a[1:], -1.0])
                    & (a > max(a.max() * 1e-6, 1.5e-10))
                )[0]
                self.add(rows[good[np.argsort(-a[good])[: 2 * self.d + 4]]])

        size = max(48, 4 * self.d) * ref
        x = seq(0, self.top, size)
        a, b, c, d, e = self.fc(x)
        clip(-scale(a))
        clip(-scale(b))
        A, B, C = c @ sol, d @ sol, e @ sol
        # minimum eigenvector of scalar Fourier block
        ang = 0.5 * np.arctan2(-2 * B, C - A)
        g, h = np.cos(ang)[:, None], np.sin(ang)[:, None]
        clip(-scale(c * g * g + 2 * d * g * h + e * h * h))
        clip(self.shared(seq(-1, 0.5, 128 * ref)))
        x = seq(4 * self.a, self.top, size)
        vals = lag(x, self.d) @ (self.ph @ sol).reshape(5, -1).T
        # optimize over the two independent projection intervals analytically
        tt = x[:, None] / (2 * self.a)
        z0 = (tt - 2) * 0.5
        z = np.minimum(z0, 1.0) * seq(0.0, 1.0, min(ref * 3, 96))
        fm = 2 * self.a
        U = np.minimum((z0 + z) ** 2, 2 * tt * (1 + z))
        V = np.minimum((z0 - z) ** 2, 2 * tt * (1 - z))
        p0, p1, p2, p3, p4 = vals.T[:, :, None]
        A = p0 + p4 * z * z
        B = p1 * fm * 0.5
        C = p3 * fm * z * 0.25
        D = p2 * (fm * fm / 16)
        high = np.full_like(z, -np.inf)
        ub = np.zeros_like(z)
        vb = np.zeros_like(z)

        def trial(u, w):
            score = A + B * (u + w) + C * (u - w) + D * (u - w) ** 2
            mask = score > high
            np.copyto(high, score, where=mask)
            np.copyto(ub, u, where=mask)
            np.copyto(vb, w, where=mask)

        # Negative rank-one Hessian allows a maximum on an edge.
        den = np.where(D < 0, 2 * D, -1.0)
        for U0 in [0.0, U]:
            trial(U0, 0.0)
            trial(U0, V)
            trial(U0, np.clip(U0 - (B - C) / den, 0.0, V))
        for V0 in [0.0, V]:
            trial(np.clip(V0 - (B + C) / den, 0.0, U), V0)
        ii = np.arange(len(x))
        jj = high.argmax(axis=1)
        clip(self.dis(x, z[ii, jj], ub[ii, jj], vb[ii, jj]))
        # use separate scans at the lower radial boundary
        z = seq(0.0, 1.0, min(40 * ref, 640))
        for w in [0.0, 1.0]:
            clip(self.dis((1 + z) * 4 * self.a, z, w * (2 * z) ** 2, 0 * z))
        return err

    def solve(self, steps=40, verbose=False, save=""):
        self.initial()
        beg = perf_counter()
        for i in range(steps):
            z = linprog(
                self.obj,
                self.mat,
                np.zeros(len(self.mat)),
                [self.eq],
                [1.0],
                bounds=self.bounds,
                method="highs-ds",
                options={
                    "dual_feasibility_tolerance": 2e-9,
                    "primal_feasibility_tolerance": 2e-9,
                    "threads": 1,
                },
            )
            if not z.success:
                print("failed", z.message, flush=True)
                return
            v = z.x
            sz = len(self.mat)
            err = self.separate(v, 2 ** min(5, 1 + i // 3))
            if verbose:
                print(i, sz, round(1e4 * z.fun, 4), err, abs(v).max(), flush=True)
            if (i >= 13 and err < 2e-9) or (i >= 14 and sz == len(self.mat)):
                break
        print(
            "grid",
            self.d,
            self.a,
            self.q,
            i,
            sz,
            "obj %.7f dc %.6f resid %.3g max %.4f time %.2f"
            % (
                1e4 * z.fun,
                1.0 - 1.0e4 * v[self.n],
                err,
                abs(v).max(),
                perf_counter() - beg,
            ),
            flush=True,
        )
        if save:
            np.savez(save, v=v, d=self.d, a=self.a, q=self.q)
        return v


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for arg, x in dict(d=11, a=4.0, q=16, rat=1.0, steps=40, save="").items():
        p.add_argument("--" + arg, type=type(x), default=x)
    p.add_argument("--verbose", action="store_true")
    p.add_argument("--mix", action="store_true")
    o = p.parse_args()
    Program(o.d, o.a, o.q, o.rat, not o.mix).solve(o.steps, o.verbose, o.save)
