"""Experimental adaptive search. Continuous verification is separate."""

from cube import Cube, cvec, mesh
import numpy as np, cvxpy as cp, sys, os, blkcvx
from math import *
from partner_search import cheb, N, peaks
from time import time
import ctypes
from pathlib import Path
from scipy import ndimage

lib = ctypes.CDLL(str(Path(__file__).with_name("collide.so").resolve()))
real = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
lib.scan.argtypes = (
    [ctypes.c_int] * 5
    + [ctypes.c_double] * 5
    + [real, real, ctypes.c_int, ctypes.c_int, real, real]
)
lib.scan.restype = None


class Fit(Cube):
    types = [(0, 0), (1, 1), (1, 2), (0, 1)]

    def __init__(self, k, p, d, s=16):
        super().__init__(0.25, k, p, d, s)
        self.Z = [cp.Variable((k, k), symmetric=True) for l in range(p + 1)]
        W = cp.hstack([cvec(m) * self.scale[l] for l, m in enumerate(self.Z)])
        V = self.G3[1, 1]
        self.G3[1, 1] = 2.5 * V + W
        self.G3[1, 2] = 1.25 * V - W / 6
        self.up = float(os.getenv("BMAX", "2.48"))
        self.lo = 3 - float(os.getenv("QX", ".625"))
        self.cap = int(os.getenv("CAP", "170000"))
        self.mode = int(os.getenv("MODE", "2"))
        if self.mode not in (0, 1, 2):
            raise ValueError("use mode 0,1 or 2")
        self.price = cp.Variable(nonneg=True)
        self.e = int(os.getenv("EXP", "4"))
        self.delta = float(os.getenv("DELTA", ".55"))
        self.h = 1
        self.rp = float(os.getenv("RP", "7e-6"))
        self.ta = float(os.getenv("TA", "2e-8"))
        self.tr = float(os.getenv("TR", "5e-8"))
        self.te = float(os.getenv("TE", "2e-6"))
        self.tp = float(os.getenv("TP", "3e-9"))
        self.limit = 4 * d + 150

    def V(self, x):
        if not self.h:
            return self.pol(x)
        w = (
            (1 - self.delta * (x[:, None] - 1)) ** self.e
            if self.e >= 0
            else np.exp(-self.delta * (x[:, None] - 1))
        )
        return self.pol(x) * (2 - x[:, None]) * w

    def grid(self, n):
        r = 1 + cheb(n)
        q = mesh(r, r, cheb(self.p + 2))
        t = mesh(r, r, r)
        q1 = q[q[:, 0] <= q[:, 1]]
        t1 = t[(t[:, 0] <= t[:, 1]) & (t[:, 1] <= t[:, 2])]
        t2 = t[t[:, 0] <= t[:, 1]]
        return [
            q1,
            q1,
            q1,
            q,
            t1,
            t1,
            t2,
            1 + cheb(100),
            -(np.linspace(0, sqrt(self.limit), self.d * 7) ** 2),
            np.linspace(sqrt(2 * self.s), sqrt(self.limit), self.d * 7) ** 2,
        ]

    def test_expr(self, q, i):
        if i < 4:
            r, s, t = q.T
            self.h = 0
            y = self.K(r, s, 2 + t * (r + s - 2), *self.types[i])
            self.h = 1
            return y
        else:
            return self.cyc(q, *[(0, 0, 0), (1, 1, 1), (1, 1, 0)][i - 4])

    def diag(self, Y, i):
        v = self.V(Y) @ self.aux[self.k * i : self.k * (i + 1)]
        return self.radial(Y) @ self.z[:, i] + v + 0.5 * self.K(Y, Y, np.zeros_like(Y), i, i)

    def shift(self, r, s, t):
        b = 2 * (r + s) - t
        y = np.clip((b - self.lo) / (self.up - self.lo), 0, 1)
        if self.mode == 1:
            return np.minimum(
                2.0, (27 / 4) * y * (1 - y) * (1.5 * (t + b - 4) / (self.up - self.lo) - y)
            )
        return np.clip(80 * np.minimum(b - self.lo, self.up - b), 0.0, 1.0) * np.minimum(
            2.0, 1.5 * (t + b - 4) / np.maximum(1.0e-14, b - self.lo) - 1
        )

    def sum3(self, U, i, j, k):
        r, s, t = U.T
        b = 2 * (r + s) - t
        a = 1 if not i or not j else (0.5 if not k else 1 / 3)
        val = self.K(r, s, t, i, 2 if i + j + k == 3 else j) + a * (self.radial(b) @ self.z[:, k])
        if i + j + k == 3:
            val += self.price * self.shift(*U.T)
        return val

    def solve(self, g):
        Y = g[7]
        G = self.z
        Q = self.rays(g[8])
        L1 = self.rays(g[9])
        cons = [self.sig @ (G[:, 0] + 10 * G[:, 1]) == 5] + [
            v >> self.tp * np.eye(v.shape[0]) for v in self.M + self.Z
        ]
        b = self.b
        cons.extend(
            [
                Q @ (G[:, 0] + 10 * G[:, 1]) <= -self.tr,
                Q @ (G[:, 0] - 2 * G[:, 1]) <= -self.tr,
                L1 @ G <= -self.tr,
            ]
        )
        for i in [0, 1]:
            cons.append(self.diag(Y, i) - b[i] / (2 if i == 0 else 4) <= -self.te)
        u = np.linspace(self.lo, self.up, 91)
        if self.mode:
            cons.append(self.radial(u) @ G[:, 1] + self.price * 6 <= -self.te)
        else:
            cons.append(self.price == 0)
        for i in range(7):
            x = g[i]
            if i < 4:
                gap = self.rp * [6, 2, 1, 1.7][i] * (1 + 5 * np.max(x[:, :2] - 1, axis=1) ** 8)
            else:
                x0 = np.maximum(0, (2 - x) * (1 - self.delta * (x - 1)) ** self.e)
                gap = self.ta * (0.012 + np.sum(x0 * np.roll(x0, 1, 1), axis=1))
            cons.append(100 * self.test_expr(g[i], i) <= -100 * gap)
        cost = (
            3 * self.price * self.cap / N
            + cp.sum(G[:, 0])
            + self.G0 / (2 * N)
            + b @ np.array([4096, 40960]) / N
        )
        prob = cp.Problem(cp.Minimize(cost), cons)
        result = prob.solve(
            solver="CVXOPT",
            kktsolver=blkcvx.setup,
            max_iters=120,
            verbose=bool(os.getenv("DEBUG")),
            feastol=0.03,
            abstol=float(os.getenv("AB", "2e-6")),
            reltol=1.0e-7,
            refinement=1,
        )
        if G.value is None:
            raise ValueError("no solution")
        self.val = 1 / (result * (self.s / (8 * pi)) ** 8)
        self.dual = [c.dual_value for c in cons[-7:]]
        self.params = [
            np.ascontiguousarray(v)
            for v in (np.array([self.G3[u].value for u in self.types]), G.value.T)
        ]
        for i in range(7):
            q = g[i][:25]
            assert np.max(abs(self.test_expr(q, i).value - self.check(q, i))) < 1.0e-8
        return self.val

    def check(self, q, i):
        r = np.empty(len(q))
        lib.scan(
            self.k,
            self.p,
            self.d,
            self.e,
            self.mode,
            self.s,
            self.delta,
            self.lo,
            self.up,
            self.price.value,
            *self.params,
            i,
            len(q),
            np.ascontiguousarray(q),
            r,
        )
        return r

    def pts(self, n, i):
        r = 1 + cheb(n)
        t = r if i >= 4 else cheb(n // 2 + 1)
        q = mesh(r, r, t)
        size = (n, n, len(t))
        j = mesh(np.arange(n), np.arange(n), np.arange(len(t)))
        if i != 3:
            mask = q[:, 0] <= q[:, 1]
            if i in (4, 5):
                mask &= q[:, 1] <= q[:, 2]
            q = q[mask]
            j = j[mask]
        z = self.check(q, i)
        box = np.full(size, -np.inf)
        box[tuple(j.T)] = z
        top = np.flatnonzero(z >= ndimage.maximum_filter(box, size=3)[tuple(j.T)])
        top = top[np.argsort(-z[top])[:160]]
        x, f = q[top], z[top]
        lo = np.array([1.0, 1.0, float(i >= 4)])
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
        if i != 3:
            e = 3 if i in (4, 5) else 2
            x[:, :e] = np.sort(x[:, :e], axis=1)
        return x, f

    def movable(self):
        def points(v):
            a, x, y, z = v.T
            grid = np.array([self.lo, self.lo + 0.0125, self.up - 0.0125, self.up])
            b = grid[a.astype(int)] + x * (grid[a.astype(int) + 1] - grid[a.astype(int)])
            d = (b - self.lo) * 2
            q = np.minimum(y, 1) * d + np.maximum(0, y - 1) * (b - 2 - d)
            return np.c_[1 + 0.25 * z * q, 1 + 0.25 * (2 - z) * q, 4 + q - b]

        def fun(v):
            return self.check(points(v), 5)

        mesh1 = np.array(
            np.meshgrid(
                np.arange(3), cheb(23), np.r_[cheb(21), 1 + cheb(21)[1:]], cheb(10), indexing="ij"
            )
        )
        shape = mesh1.shape[1:]
        v = mesh1.reshape(4, -1).T
        a = fun(v).reshape(shape)
        ix = np.flatnonzero(a >= ndimage.maximum_filter(a, size=(1, 3, 3, 3)))
        ix = ix[np.argsort(-a.ravel()[ix])[:90]]
        v, f = v[ix], a.ravel()[ix]
        for j in range(25):
            h = 0.042 * 0.63**j
            for k in (1, 2, 3):
                L = 2.0 if k == 2 else 1.0
                l = v.copy()
                r = v.copy()
                l[:, k] = np.maximum(0.0, v[:, k] - h)
                r[:, k] = np.minimum(L, v[:, k] + h)
                y, z = fun(np.vstack([l, r])).reshape(2, -1)
                m = v.copy()
                m[:, k] = np.clip(
                    m[:, k]
                    + h * np.clip(0.5 * (y - z) / np.minimum(y + z - 2 * f, -1.0e-50), -1, 1),
                    0,
                    L,
                )
                for b, w in ((m, fun(m)), (l, y), (r, z)):
                    ok = w > f
                    f[ok] = w[ok]
                    v[ok] = b[ok]
        return points(v), f

    def scan(self, n, i):
        p = [self.pts(k, i) for k in [n - 16, n, n + 13]]
        if i == 5:
            p.append(self.movable())
        return tuple(map(np.concatenate, zip(*p)))

    # other tests
    def separate(self, n):
        out = [self.scan(n, i) for i in range(7)]

        one = []
        for i in [0, 1]:
            x, y = peaks(
                np.linspace(1.0, 2.0, 3001),
                lambda u: self.diag(u, i).value - self.b.value[i] / (2 if i == 0 else 4),
            )
            ok = (x >= 1) & (x <= 2)
            one.append((x[ok], y[ok]))
        out.append(tuple(map(np.concatenate, zip(*one))))
        for j in [0, 1]:
            t = np.linspace(sqrt((j * 2) * self.s), sqrt(self.limit), self.d * 60) ** 2
            t = t if j else -t[::-1]
            A = self.z.value if j else self.z.value @ np.array([[1.0, 1.0], [10.0, -2.0]])
            loc = []
            for a in A.T:
                x, y = peaks(t, lambda u: self.rays(u) @ a)
                ok = x >= 2 * self.s if j else x <= 0
                loc.append((x[ok], y[ok]))
            out.append(tuple(map(np.concatenate, zip(*loc))))
        return out

    def save(self, name, g):
        a = dict(
            val=self.val,
            mode=self.mode,
            collision=[self.lo, self.up, self.cap, self.price.value],
            base=[self.k, self.p, self.d, self.s, self.e, self.delta],
            z=self.z.value,
            b=self.b.value,
            G0=self.G0.value,
            aux=self.aux.value,
            G=self.G.value,
            Z=np.array([v.value * self.scale[j] for j, v in enumerate(self.Z)]),
        )
        a.update({f"g{i}": v for i, v in enumerate(g)})
        a.update({f"d{i}": v for i, v in enumerate(self.dual)})
        np.savez(name, **a)

    def run(self, name, n, steps):
        start = time()
        g = self.grid(n)
        if os.getenv("INIT"):
            old = np.load(os.getenv("INIT") + ".npz")
            for i in range(10):
                src = old[f"g{i}"]
                if i < 7 and os.getenv("REDUCE"):
                    active = old[f"d{i}"]
                    src = src[active > float(os.getenv("ACT", "5.e-9"))]
                g[i] = np.unique(np.concatenate([g[i], src]), axis=0)
        a0 = 1 + cheb(100)
        a0 = np.unique(np.r_[a0, 4 - self.lo, 4 - self.up])
        g[5] = np.r_[g[5], np.c_[np.ones(len(a0)), np.ones(len(a0)), a0]]
        for ii in [8, 9]:
            g[ii] = np.unique(np.r_[g[ii], np.linspace(345, 900, 15) * (1 if ii == 9 else -1.0)])
        if os.getenv("ADD"):
            more = np.load(os.getenv("ADD") + ".npz")
            for i in range(7):
                g[i] = np.unique(np.r_[g[i], more[f"g{i}"]], axis=0)
        print("start", name, [len(x) for x in g])
        for step in range(steps):
            val = self.solve(g)
            self.save(name, g)
            print(
                "solve",
                step,
                round(time() - start, 1),
                val,
                *map(len, g),
                np.round(self.b.value, 9),
                round(self.price.value, 9),
            )
            r = self.separate(int(os.getenv("DENSE", "35")))
            print("errs", step, round(time() - start, 1), *[float("%.3g" % y.max()) for x, y in r])
            print("arg", *(np.round(x[y.argmax()], 5) for x, y in r[:7]))
            add = 0
            for i, (x, y) in enumerate(r):
                tol = (
                    self.rp
                    if i < 4
                    else 0.06 * self.ta
                    if i < 7
                    else self.te
                    if i == 7
                    else self.tr
                )
                idx = np.where(y >= -0.35 * tol)[0]
                idx = idx[np.argsort(-y[idx])]
                if i < 7:
                    _, ix = np.unique(np.round(x[idx], 5), axis=0, return_index=True)
                    idx = idx[ix]
                g[i] = np.unique(np.concatenate([g[i], np.round(x[idx], 12)]), axis=0)
                add += len(idx)
            if add == 0 or all(
                y.max() < (-5.0e-10 if j >= 4 else -1.0e-8) for j, (x, y) in enumerate(r)
            ):
                break


if __name__ == "__main__":
    k, p, d, n, s = map(int, sys.argv[1:6])
    Fit(k, p, d, s).run(sys.argv[6], n, int(os.getenv("IT", "14")))
