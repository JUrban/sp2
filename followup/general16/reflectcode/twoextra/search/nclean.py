import numpy as np, cvxpy as cp, sys, os, blkcvx
from math import *
from partner_search import Model, angle, cheb, N, peaks
from pathlib import Path
from scipy import ndimage
import ctypes

lib = ctypes.CDLL(str(Path(__file__).with_name("nscan.so").resolve()))
rr = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
ii = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
lib.scan.argtypes = (
    [ctypes.c_int] * 4 + [ctypes.c_double] * 2 + [rr, rr, rr, ii] + [ctypes.c_int] * 2 + [rr, rr]
)
lib.scan.restype = None
from itertools import product, combinations_with_replacement
from time import time


def mesh(*v):
    return np.stack(np.meshgrid(*v, indexing="ij"), axis=-1).reshape(-1, len(v))


def cvec(M):
    return cp.reshape(M, (M.size,), order="C")


def fl(v, x):
    return float(os.getenv(v, x))


class Nine(Model):
    tri = [(0, 0, 0), (1, 1, 1), (0, 1, 1), (0, 2, 2), (0, 3, 3), (1, 3, 3), (2, 3, 3)]

    def __init__(self, k, p, d, s=16):
        super().__init__(1, p, k, d)
        self.s = s
        self.scale = [0.005, 0.35, 1, 1] + [2.0] * (p + 1)
        self.H = H = int(os.getenv("GROUP", "8"))
        m = H + 1
        o = H - 1
        self.sizes = np.array([1, o, 1, 2 * o])
        self.F = np.array(
            [[1, v, x * y, v * (x + y)] for v in [o, -1] for x, y in [(-1, -1), (-1, 1), (1, 1)]]
        )

        def main(j):
            from scipy.sparse import coo_matrix

            t = int(j == 0)
            n = 4 * k + t
            a, b = np.triu_indices(n)
            ok = ((a - t) // k != 1) | ((b - t) // k != 2)
            a, b = a[ok], b[ok]
            z = np.arange(len(a))
            W = coo_matrix((np.ones(len(a)), (a * n + b, z)), shape=(n * n, len(a)))
            V = coo_matrix(((a != b) * 1.0, (b * n + a, z)), shape=(n * n, len(a)))
            return cp.reshape((W + V) @ cp.Variable(len(a)), (n, n), order="C")

        self.M = [main(j) for j in range(p + 1)]
        self.aux = self.M[0][0, 1:] * np.sqrt(self.scale[0]) * self.center
        self.G0 = self.M[0][0, 0] * (self.center**2)
        self.b = cp.Constant(np.zeros(4))
        self.z = cp.Variable((d + 1, 4))
        self.w = {}
        for i, j, z in self.tri:
            for a, b, c in [(i, j, z), (j, z, i), (z, i, j)]:
                self.w[a, b, c] = 1.0
                self.w[b, a, c] = 1.0
        self.q = {key: 1.0 for key in self.w}
        for i in range(1, 4):
            self.q[i, i, 0] = 0.5
        a = fl("AA", 0.65)
        b = fl("BB", 0.15)
        self.q[1, 1, 1] = a
        self.q[3, 3, 1] = (1 - a) / 2
        self.q[3, 3, 2] = 1 / o
        self.q[1, 3, 3] = self.q[3, 1, 3] = (1 - b) / 2
        self.q[2, 3, 3] = self.q[3, 2, 3] = b
        self.q = {K: min(v * fl("MULT", 1), 1) for K, v in self.q.items()}
        self.pairs = [key for key in self.w if key[0] <= key[1]]
        self.mat = {}
        for i, j, h in self.w:
            self.mat[i, j, h] = self.w[i, j, h] * cp.hstack(
                [
                    cvec(t[-4 * k :, -4 * k :][i * k : i * k + k, j * k : j * k + k])
                    * self.scale[l]
                    for l, t in enumerate(self.M)
                ]
            )
        self.e = 4
        self.delta = 0.55
        self.extra = []
        # The standard, sign and tensor product representations.
        self.P = [cp.Variable((k, k), symmetric=True) for a in range(p + 1)]
        self.W = [cp.Variable((k, k), symmetric=True) for a in range(p + 1)]
        self.TU = [cp.Variable((k, k), symmetric=True) for a in range(p + 1)]
        m = self.mat

        def block(t, i, j):
            return t[-4 * k :, -4 * k :][i * k : i * k + k, j * k : j * k + k]

        for j, t in enumerate(self.M):
            A = block(t, 1, 3)
            self.extra += [
                cp.bmat([[self.P[j], -A], [-A.T, self.W[j]]]),
                *([self.TU[j], block(t, 3, 3) + (self.TU[j] - self.W[j]) / (o - 1)]),
            ]

        def allj(v):
            return cp.hstack([cvec(t) * self.scale[l] for l, t in enumerate(v)])

        P, W, T = map(allj, (self.P, self.W, self.TU))
        m[1, 1, 0] = m[1, 1, 0] + P
        m[1, 1, 1] = m[1, 1, 1] - P / (o - 1)
        m[3, 3, 0] = 2 * m[3, 3, 0] + (1 - 1 / (o - 1)) * W + (o / (o - 1)) * T
        m[3, 3, 1] = 2 * m[3, 3, 1] - 2 * W / (o - 1)
        m[3, 3, 2] = (W - T) * (o / (o - 1))
        m[1, 3, 3] *= o / (o - 1)
        m[3, 1, 3] *= o / (o - 1)

    def V(self, x, yes):
        v = self.pol(x)
        return (
            v if not yes else v * (2 - x[:, None]) * (1 - self.delta * (x[:, None] - 1)) ** self.e
        )

    def K(self, r, s, t, i, j, a, yes=True):
        w = angle((r + s - t) / (2 * np.sqrt(r * s)), self.p)
        X = self.V(r, yes)[:, :, None] * self.V(s, yes)[:, None, :]
        G = (w[:, :, None, None] * X[:, None, :, :]).reshape(len(r), -1)
        return G @ self.mat[i, j, a]

    def term(self, U, i, j, a):
        r, s, t = U.T
        return self.K(r, s, t, i, j, a) + self.q[i, j, a] * (
            self.radial(2 * (r + s) - t) @ self.z[:, a]
        )

    def cyc(self, U, i, j, a):
        return (
            self.term(U, i, j, a)
            + self.term(U[:, [1, 2, 0]], j, a, i)
            + self.term(U[:, [2, 0, 1]], a, i, j)
        )

    def diag(self, Y, i):
        v = self.V(Y, True) @ self.aux[self.k * i : self.k * (i + 1)]
        return self.radial(Y) @ self.z[:, i] + v + 0.5 * self.K(Y, Y, np.zeros_like(Y), i, i, 0)

    def tests(self):
        return self.pairs + self.tri

    def ist(self, i):
        return i >= len(self.pairs)

    def grid0(self, n, i, ids=False):
        X = 1 + cheb(n)
        Y = X if self.ist(i) else cheb(n // 2 + 2 if ids else self.p + 2)
        q = mesh(X, X, Y)
        a, b, c = self.tests()[i]
        j = mesh(np.arange(n), np.arange(n), np.arange(len(Y))) if ids else None
        h = np.ones(len(q), dtype=bool)
        if a == b:
            h &= q[:, 0] <= q[:, 1]
        if self.ist(i) and b == c:
            h &= q[:, 1] <= q[:, 2]
        return (q[h], j[h], (n, n, len(Y))) if ids else q[h]

    def grid(self, n):
        Q = np.r_[
            np.linspace(0, sqrt(self.limit), self.d * 7) ** 2, np.linspace(self.limit + 3, 900, 20)
        ]
        S = np.r_[
            np.linspace(sqrt(2 * self.s), sqrt(self.limit), self.d * 7) ** 2,
            np.linspace(self.limit + 3, 900, 20),
        ]
        return [self.grid0(n, i) for i in range(len(self.tests()))] + [1 + cheb(100), -Q, S]

    def expr(self, U, h):
        i, j, k = self.tests()[h]
        if self.ist(h):
            return self.cyc(U, i, j, k)
        r, s, t = U.T
        return self.K(r, s, 2 + t * (r + s - 2), i, j, k, False)

    def solve(self, g):
        G = self.z
        Y = g[-3]
        cons = [self.sig @ (G @ self.F[2]) == self.H + 1] + [
            v >> self.tp * np.eye(v.shape[0]) for v in self.M + self.extra
        ]
        cons.extend(
            [
                self.rays(g[-2]) @ G @ self.F.T <= -self.tr,
                self.rays(g[-1][g[-1] >= 2 * self.s]) @ G[:, :4] <= -self.tr,
            ]
        )
        for i in range(4):
            cons.append(self.diag(Y, i) - self.b[i] / [2, 4, self.H, 4][i] <= -self.te)
        for i, x in enumerate(g[:-3]):
            if not self.ist(i):
                gap = self.rp * (1 + 5 * np.max(x[:, :2] - 1, axis=1) ** 8)
            else:
                x0 = np.maximum(0, (2 - x) * (1 - self.delta * (x - 1)) ** self.e)
                gap = self.ta * (0.012 + np.sum(x0 * np.roll(x0, 1, 1), axis=1))
            cons.append(100 * self.expr(x, i) <= -100 * gap)
        cost = (
            cp.sum(G[:, 0]) + self.G0 / (2 * N) + (self.b @ self.sizes) * 65536 / (4 * self.H * N)
        )
        prob = cp.Problem(cp.Minimize(cost), cons)
        result = prob.solve(
            solver="CVXOPT",
            kktsolver=blkcvx.setup,
            max_iters=120,
            verbose=bool(os.getenv("DETAIL")),
            feastol=0.03,
            abstol=fl("AB", 6.0e-6),
            reltol=1.0e-6,
            refinement=1,
        )
        self.val = 1 / (result * (self.s / (8 * pi)) ** 8)
        self.dual = [v.dual_value for v in cons[-len(self.tests()) :]]
        self.params = []
        self.ZT = np.ascontiguousarray(G.value.T)
        for h, (i, j, k) in enumerate(self.tests()):
            rows = [(i, j, k), (j, k, i), (k, i, j)] if self.ist(h) else [(i, j, k)]
            self.params.append(
                (
                    np.ascontiguousarray([self.mat[t].value for t in rows]),
                    np.array([self.q[t] for t in rows]),
                    np.array([t[2] for t in rows], dtype=np.int32),
                )
            )
            w = g[h][:40]
            assert np.max(abs(self.check(w, h) - self.expr(w, h).value)) < 1.0e-8
        return self.val

    def check(self, x, h):
        y = np.empty(len(x))
        mat, coeff, R = self.params[h]
        lib.scan(
            self.k,
            self.p,
            self.d,
            self.e,
            self.s,
            self.delta,
            mat,
            self.ZT,
            coeff,
            R,
            int(self.ist(h)),
            len(x),
            np.ascontiguousarray(x),
            y,
        )
        return y

    def save(self, name, g):
        a = dict(
            val=self.val,
            base=[
                self.k,
                self.p,
                self.d,
                self.s,
                self.e,
                self.delta,
                self.H,
                self.q[1, 1, 1],
                self.q[2, 3, 3],
                fl("U", 0.5),
            ],
            b=self.b.value,
            z=self.ZT,
            extra=np.array(
                [
                    v.value * self.scale[i % (self.p + 1)]
                    for i, v in enumerate(self.P + self.W + self.TU)
                ]
            ),
        )
        for i, v in enumerate(self.M):
            sc = np.array(([self.center] if i == 0 else []) + [sqrt(self.scale[i])] * 4 * self.k)
            a[f"M{i}"] = v.value * sc[:, None] * sc
        a.update({f"g{i}": v for i, v in enumerate(g)})
        a.update({f"d{i}": v for i, v in enumerate(self.dual)})
        np.savez(name, **a)

    def pts(self, n, i):
        q, j, size = self.grid0(n, i, True)
        z = self.check(q, i)
        box = np.full(size, -np.inf)
        box[tuple(j.T)] = z
        top = np.flatnonzero(z >= ndimage.maximum_filter(box, size=3)[tuple(j.T)])
        top = top[np.argsort(-z[top])[:160]]
        x, f = q[top], z[top]
        lo = np.array([1.0, 1.0, float(self.ist(i))])
        for a in range(19):
            h = 0.034 * 0.62**a
            for k in range(3):
                p = x.copy()
                m = x.copy()
                p[:, k] = np.minimum(lo[k] + 1, p[:, k] + h)
                m[:, k] = np.maximum(lo[k], m[:, k] - h)
                v, w = self.check(np.vstack([p, m]), i).reshape(2, -1)
                t = x.copy()
                t[:, k] = np.clip(
                    t[:, k]
                    + h * np.clip(0.5 * (w - v) / np.minimum(v + w - 2 * f, -1.0e-80), -1.0, 1.0),
                    lo[k],
                    lo[k] + 1,
                )
                for u, y in [(t, self.check(t, i)), (p, v), (m, w)]:
                    ok = y > f
                    x[ok] = u[ok]
                    f[ok] = y[ok]
        a, b, c = self.tests()[i]
        l, r = 0, 3
        if a != b:
            l = 1
        if not self.ist(i) or b != c:
            r = 2
        if r - l > 1:
            x[:, l:r] = np.sort(x[:, l:r], axis=1)
        return x, f

    def separate(self, n):
        out = [self.pts(n, i) for i in range(len(self.tests()))]
        one = []
        for i in range(4):
            x, y = peaks(
                np.linspace(1.0, 2.0, 3001),
                lambda u: self.diag(u, i).value - self.b.value[i] / [2, 4, self.H, 4][i],
            )
            ok = (x >= 1) & (x <= 2)
            one.append((x[ok], y[ok]))
        out.append(tuple(map(np.concatenate, zip(*one))))
        for j in [0, 1]:
            t = np.linspace(sqrt((j * 2) * self.s), sqrt(self.limit), self.d * 60) ** 2
            t = t if j else -t[::-1]
            A = self.z.value if j else self.z.value @ self.F.T
            loc = []
            for i, a in enumerate(A.T):
                x, y = peaks(t, lambda u: self.rays(u) @ a)
                ok = x >= (2) * self.s if j else x <= 0
                loc.append((x[ok], y[ok]))
            out.append(tuple(map(np.concatenate, zip(*loc))))
        return out

    def run(self, name, n):
        self.rp = fl("RP", 1.0e-6)
        self.ta = fl("TA", 1.0e-7)
        self.tr = fl("TR", 5.0e-7)
        self.te = fl("TE", 1.0e-5)
        self.tp = fl("TP", 5.0e-9)
        N = len(self.tests())
        g = self.grid(n)
        st = time()
        if os.getenv("INIT"):
            old = np.load(os.getenv("INIT") + ".npz")
            for i in range(N + 3):
                v = old[f"g{i}"]
                if i == N + 2:
                    v = v[v >= 2 * self.s]
                if i < N and os.getenv("REDUCE"):
                    v = v[old[f"d{i}"] > fl("ACT", 5.0e-9)]
                g[i] = np.unique(np.concatenate([g[i], v]), axis=0)
        print("init", self.tests(), self.q, flush=True)
        for k in range(int(os.getenv("IT", "12"))):
            print("start", k, round(time() - st, 2), list(map(len, g)), flush=True)
            val = self.solve(g)
            self.save(name, g)
            print(
                "solve",
                k,
                round(time() - st, 2),
                val,
                self.b.value,
                self.sig @ self.z.value,
                flush=True,
            )
            out = self.separate(int(os.getenv("DENSE", "35")))
            print(
                "errs",
                k,
                round(time() - st, 2),
                *[float("%.3g" % y.max()) for x, y in out],
                flush=True,
            )
            add = 0
            for i, (x, y) in enumerate(out):
                tol = (
                    self.rp
                    if i < len(self.pairs)
                    else 0.06 * self.ta
                    if i < N
                    else self.te
                    if i == N
                    else self.tr
                )
                idx = np.where(y >= -0.4 * tol)[0]
                idx = idx[np.argsort(-y[idx])]
                if i < N:
                    _, ix = np.unique(np.round(x[idx], 5), axis=0, return_index=True)
                    idx = idx[ix]
                g[i] = np.unique(np.concatenate([g[i], np.round(x[idx], 12)]), axis=0)
                add += len(idx)
            if not add or all(y.max() < -1.0e-9 for x, y in out):
                break


if __name__ == "__main__":
    k, p, d, n, s = map(int, sys.argv[1:6])
    Nine(k, p, d, s).run(sys.argv[6], n)
