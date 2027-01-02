"""Fixed mean contact count. Numerical upper-bound search for the intensity."""

import argparse
from time import perf_counter
import numpy as np
from scipy.special import comb
from pivot import Pivot
from spatial import Program, combine
from directions import lag, G, scale, seq


def one_axis(d):
    m = d + 1
    v = comb(np.arange(m) + 7, 7)
    D = np.eye(m) + 2 * np.triu(v[:, None] / v[None, :], 1)
    I = np.eye(m)
    O = np.zeros_like(I)
    T = np.block([[I, D], [O, -D @ D]]) * np.tile((-1.0) ** np.arange(m), 2)
    assert abs(T @ T - np.eye(2 * m)).max() < 1e-8
    sp = np.diag(np.repeat([1.0, 0.2], m))[:, :-1]
    return sp, T @ sp


class Joint(Program):
    def __init__(self, m=7000, d=11, a=4.0, q=16, degree=25, k=2.0, mixed=True):
        super().__init__(d, a, q, 1.0, False)
        self.m = m
        self.k = k
        self.ka = degree
        self.b = 2 / (1 / a + 1 / k)
        self.db = (d + degree) // 2
        self.bs, self.bp = one_axis(self.db)
        self.fold = mixed
        # The single, mixed, and pair kernels are A, B/m, C/m.
        self.size = self.n + q + 1 + degree + 1 + self.bs.shape[1]
        self.topa = 5 * degree + 68
        self.topb = 5 * self.db + 60
        self.term0 = self.cent([0.0])[0]
        self.term4 = m * self.cent([4.0])[0]
        self.Pb = 2 * self.mixed(np.array([1.0]), np.array([1.0]))[0]
        self.cc = np.r_[self.obj, np.zeros(self.size - len(self.obj))]
        self.cc[self.n] -= m
        self.obj = self.cc + self.term0 + self.term4 + self.Pb
        z = self.psd(np.array([0.0]))
        # scalar block is scaled by (1,sqrt m,sqrt m) on the original variables.
        self.eq = (
            z[0, 0]
            + np.sqrt(m) * z[1, 0]
            + m * (z[3, 0] + z[5, 0] / 256 + z[4, 0] / 8) / 4
        ) / 16
        self.bounds += [(-300.0, 300.0)] * (self.size - len(self.bounds))

    def embed(self, v, start):
        return np.pad(v, ((0, 0), (start, self.size - start - v.shape[1])))

    def cent(self, t, weight=True):
        x = 2 * self.k * np.asarray(t)
        y = lag(x, self.ka) * (-1.0) ** np.arange(self.ka + 1)
        if weight:
            y *= np.exp(-0.5 * x[:, None])
        return self.embed(y, self.n + self.q + 1)

    def axis(self, x, M):
        co = np.einsum(
            "ni,kij->nkj", lag(x, self.db), M.reshape(2, self.db + 1, -1), optimize=True
        )
        return co[:, 0], co[:, 1]

    def mixed(self, t, p2, weight=True):
        x = 2 * self.b * np.asarray(t)
        f, g = self.axis(x, self.bp)
        z = f + 2 * self.b * p2[:, None] * g
        if weight:
            z *= np.exp(-0.5 * x[:, None])
        return self.embed(z, self.size - z.shape[1])

    def psd(self, x):
        # x = 2*pi^2 |xi|^2 / a. Exponentials factor since 2/b=1/k+1/a.
        ca = (np.pi / self.k) ** 8
        cb = (np.pi / self.b) ** 8 / np.sqrt(self.m)
        cc = (np.pi / self.a) ** 8
        va = ca * self.embed(lag(x * self.a / self.k, self.ka), self.n + self.q + 1)
        xb = x * self.a / self.b
        f, g = self.axis(xb, self.bs)
        bx = cb * self.embed(f, self.size - f.shape[1])
        by = cb * self.embed(g * xb[:, None], self.size - g.shape[1])
        _, _, s, h, e = self.fc(x)
        return np.array([va, bx, by, *[cc * self.embed(w, 0) for w in (s, h, e)]])

    def shared(self, z):
        x = 4 * self.a * (1 - z)
        m = combine(self.physical(x), z, np.zeros_like(x), x * x / (2 * self.a))
        y = self.embed(
            np.column_stack([np.exp(-0.5 * x[:, None]) * m, G(z, self.q)]), 0
        )
        if self.fold:
            y += np.where(z == 0.5, 1.0, 2.0)[:, None] * self.mixed(
                5 - 4 * z, (1 - 2 * z) ** 2
            )
        return scale(y)

    def singles(self, ref):
        sa = seq(4, self.topa / (2 * self.k), max(64, 5 * self.ka) * ref)
        sb = seq(3, self.topb / (2 * self.b), max(64, 5 * self.db) * ref)
        return (
            scale(self.cent(sa, False)),
            scale(self.mixed(sb, np.zeros_like(sb), False)),
            scale(self.mixed(sb, np.minimum(sb, ((sb - 3) / 2) ** 2), False)),
        )

    def initial(self):
        super().initial()
        self.add(-self.term0[None, :])
        for r in self.singles(1):
            self.add(r)
        x = seq(0, max(self.topa * self.k / self.a, self.top), max(100, 5 * self.ka))
        a, b, c, d, e, f = self.psd(x)
        self.add(-scale(a))
        for t in (1.0, -1.0, 20.0, -20.0):
            self.add(-scale(a + 2 * t * b + t * t * d))
            self.add(-scale(a + 2 * t * (b + c) + t * t * (d + 2 * e + f)))

    def separate(self, v, ref):
        ans = super().separate(v, ref)

        def clip(rows):
            nonlocal ans
            y = rows @ v
            ans = max(ans, y.max())
            good = np.where(
                (y >= np.r_[-10.0, y[:-1]])
                & (y >= np.r_[y[1:], -10.0])
                & (y > max(y.max() * 1e-6, 1.5e-10))
            )[0]
            if len(good):
                self.add(rows[good[np.argsort(-y[good])[: 2 * self.ka]]])

        for r in self.singles(ref):
            clip(r)
        x = seq(
            0, max(self.topa * self.k / self.a, self.top), max(96, 5 * self.ka) * ref
        )
        a, b, c, d, e, f = self.psd(x)
        clip(-scale(a))
        # balance individual coefficient norms for eigenvector choice
        u, w, h = [1 / np.sqrt(abs(row).max(axis=1)) for row in (a, d, f)]
        aa, bb, cc, dd, ee, ff = a @ v, b @ v, c @ v, d @ v, e @ v, f @ v
        mats = np.array(
            [
                [aa * u * u, bb * u * w, cc * u * h],
                [bb * u * w, dd * w * w, ee * w * h],
                [cc * u * h, ee * w * h, ff * h * h],
            ]
        ).transpose(2, 0, 1)
        lam, vec = np.linalg.eigh(mats)
        for i in [0, 1]:
            if (lam[:, i] < 0).any():
                p, q, r = (vec[:, :, i] * np.stack((u, w, h), axis=1)).T[:, :, None]
                clip(
                    -scale(
                        p * p * a
                        + 2 * p * q * b
                        + 2 * p * r * c
                        + q * q * d
                        + 2 * q * r * e
                        + r * r * f
                    )
                )
        return ans

    def solve(self, steps=80, verbose=False, save=""):
        self.initial()
        beg = perf_counter()
        lp = Pivot(self.obj, self.eq, self.bounds)
        for i in range(steps):
            fun, v = lp.minimize(self.mat)
            sz = len(self.mat)
            err = self.separate(v, 2 ** min(4, 1 + i // 5))
            parts = np.array(
                [p @ v for p in (self.term0, self.term4, self.Pb, self.cc)]
            )
            if verbose:
                print(
                    i,
                    sz,
                    round(fun, 8),
                    "%.3g" % err,
                    "%.3g" % abs(v).max(),
                    np.round(parts, 5),
                    flush=True,
                )
            if (i >= 16 and err < 1.6e-8) or (i >= 16 and sz == len(self.mat)):
                break
        print(
            "grid",
            self.d,
            self.a,
            self.ka,
            self.k,
            self.m,
            i,
            sz,
            "obj %.7f resid %.3g max %.4f time %.2f"
            % (fun, err, abs(v).max(), perf_counter() - beg),
            np.round(parts, 7),
            flush=True,
        )
        if save:
            np.savez(
                save, v=v, d=self.d, a=self.a, q=self.q, k=self.k, ka=self.ka, m=self.m
            )
        return v


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for arg, x in dict(
        m=7000, d=11, a=4.0, q=16, k=2.0, degree=25, steps=80, save=""
    ).items():
        p.add_argument("--" + arg, type=type(x), default=x)
    p.add_argument("--verbose", action="store_true")
    p.add_argument("--nofold", action="store_true")
    o = p.parse_args()
    Joint(o.m, o.d, o.a, o.q, o.degree, o.k, not o.nofold).solve(
        o.steps, o.verbose, o.save
    )
