from math import sqrt
from wcy import Joint, mesh, np, cp, N, os, blkcvx, time, pi, fl
from pathlib import Path
from partner_search import cheb
import sys
from scipy import ndimage
import ctypes
from partner_search import peaks
from scipy.optimize import minimize

lib = ctypes.CDLL(str(Path(__file__).with_name("more.so")))
rr = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
lib.scan.argtypes = [rr] * 4 + [ctypes.c_int] * 2 + [rr] * 2
lib.scan.restype = None


class Fit(Joint):
    def __init__(self, l, h, k, K, p, d, s):
        super().__init__(l, h, k, K, p, d, s)
        assert l >= 0.25 and l <= 0.5 and 1 + l < h <= 2
        self.ops = [(fl("DX", 0.5), int(fl("EX", 8))), (fl("DY", 0.8), int(fl("EY", 4)))]
        self.base = np.array(
            [k, K, p, d, self.ops[0][1], self.ops[1][1], l, h, s, self.ops[0][0], self.ops[1][0]],
            dtype=float,
        )
        self.dom = [(1, h, 1, h), (1, h, h, 2), (h, 2, h, 2), (1, h, 2, 3), (h, 2, 2, 3)]
        self.intv = [(1, h), (l, max(h / 4, l)), (max(h / 4, l), 1)]
        self.st = fl("ST", 1.0e-6)
        self.tp = fl("TP", 3.0e-9)
        self.tr = fl("TR", 7.0e-8)

    def V(self, x, t):
        l, h, k = (self.l, 1, self.k) if not t else (1, self.h, self.K)
        d, e = self.ops[t]
        return (
            np.polynomial.chebyshev.chebvander(2 * (x - l) / (h - l) - 1, k - 1)
            * (1 - d * (x[:, None] - l)) ** e
        )

    def coord(self, m, i):
        l, h = self.l, self.h
        x, y, z = m.T
        if i < 4:
            start = l if i in (0, 2) else 1
            end = 1 if start < 1 else h
            r = start + (end - start) * x
            s = 1 + (h - 1) * y
            a = h + (r + s - h) * z if i < 2 else 1 + (h - 1) * z
            if i == 0:
                s = np.maximum(h - r, 1)
                s = s + (h - s) * y
                a = h + (r + s - h) * z
            if i == 2:
                a = s + (np.minimum(h, s + r) - s) * z
        elif i == 12:
            r = l + (h - 1 - l) * x
            s = 1 + (h - r - 1) * y
            a = r + s + (h - r - s) * z
        elif i < 9:
            A, B, C, D = self.dom[i - 4]
            t = (A + C) / 2 + (min(2, (B + D) / 2) - (A + C) / 2) * x
            left = np.maximum(l, t - 1)
            r = left + (t / 2 - left) * y
            s = t - r
            u = np.maximum(A, 2 * t - D)
            v = np.minimum(t, np.minimum(B, 2 * t - C))
            a = u + (v - u) * z
        else:
            start, end = self.intv[i - 9]
            r = start + (end - start) * x
            s = a = 0 * x
        return np.column_stack([r, s, a])

    def grid(self, n):
        x = cheb(n)
        out = []
        for i in range(13):
            if i < 9 or i == 12:
                a = x
                if 4 <= i < 9:
                    A, B, C, D = self.dom[i - 4]
                    t0 = A + C
                    t1 = min(4, B + D)
                    a = np.unique(
                        np.clip(
                            np.r_[x, (np.array([2 + 2 * self.l, A + D, B + C]) - t0) / (t1 - t0)],
                            0,
                            1,
                        )
                    )
                w = self.coord(mesh(a, x, x), i)
                if i == 1:
                    w = w[w[:, 0] <= w[:, 1]]
                if i == 2:
                    w = w[w[:, 1] <= w[:, 2]]
                if i == 3:
                    w = w[(w[:, 0] <= w[:, 1]) & (w[:, 1] <= w[:, 2])]
                w = np.unique(w.round(14), axis=0)
            else:
                w = np.unique(self.coord(mesh(cheb(107), [0], [0]), i), axis=0)
            out.append(w)
        x = np.r_[
            np.linspace(0, sqrt(self.limit), self.d * 7) ** 2, np.linspace(self.limit + 3, 900, 20)
        ]
        y = np.r_[
            np.linspace(sqrt(self.h * self.s), sqrt(self.limit), self.d * 7) ** 2,
            np.linspace(self.limit + 3, 900, 20),
        ]
        return out + [-x, y]

    def expr(self, m, i):
        r, s, a = m.T
        if i == 12:
            return self.K0(s, a, r, 1, 1) + self.K0(r, a, s, 0, 1)
        if i in (0, 1):
            return self.K0(r, s, a, i, 1)
        if i in (2, 3):
            j = i - 2
            return self.K0(r, s, a, j, 1) + self.K0(r, a, s, j, 1) + self.K0(s, a, r, 1, 1)
        if i in range(4, 9):
            b = 2 * (r + s) - a
            val = self.K0(r, s, a)
            if i in (4, 5, 7):
                val += self.K0(r, a, s, 0, 1) + self.K0(s, a, r, 0, 1)
            if i == 4:
                val += self.K0(r, b, s, 0, 1) + self.K0(s, b, r, 0, 1)
            if i in (4, 5):
                val += self.D(a, 1)
            if i == 6:
                val += self.radial(a) @ self.z
            val += self.D(b, 1) if i == 4 else self.radial(b) @ self.z
            return val
        if i == 9:
            return self.D(r, 1)
        if i == 10:
            return self.D(r, 0) + self.D(4 * r, 1) + self.K0(r, 4 * r, r, 0, 1)
        return self.D(r, 0) + self.radial(4 * r) @ self.z

    def solve(self, g):
        cons = [self.sig @ self.z == 1] + [m >> self.tp * np.eye(m.shape[0]) for m in self.M]
        cons.extend([self.rays(x) @ self.z <= -self.tr for x in g[-2:]])
        self.ep = [0.2, 0.15, 0.25, 0.25, 2.0, 2.0, 2.0, 2.0, 2.0, 0.5, 4.0, 4.0, 0.25]
        self.ep = np.array(self.ep) * self.st
        for i, x in enumerate(g[:-2]):
            d = 10 if i in (2, 3) else 20 if i in (0, 1) else 1
            if i == 10 and self.l >= self.h / 4:
                cons.append(cp.Constant([0.0]) <= 1)
            else:
                cons.append(d * self.expr(x, i) <= -d * self.ep[i])
        cost = cp.sum(self.z) + self.G0 / (2 * N)
        prob = cp.Problem(cp.Minimize(cost), cons)
        result = prob.solve(
            solver="CVXOPT",
            kktsolver=blkcvx.setup,
            max_iters=130,
            feastol=0.01,
            abstol=fl("AB", 1.0e-6),
            reltol=1.0e-6,
            refinement=1,
        )
        assert np.isfinite(result)
        self.val = 1 / result * (8 * pi / self.s) ** 8
        self.G = np.array(
            [
                m.value[-self.k - self.K :, -self.k - self.K :] * self.scale[i]
                for i, m in enumerate(self.M)
            ]
        )
        self.C = np.ascontiguousarray(np.r_[self.aux[0].value, self.aux[1].value])
        self.Z = np.ascontiguousarray(self.z.value)
        self.dual = [v.dual_value for v in cons[-13:]]
        for i, x in enumerate(g[:-2]):
            z = x[:24]
            if i == 10 and self.l >= self.h / 4:
                continue
            err = np.max(abs(self.check(z, i) - self.expr(z, i).value))
            assert err < 1.0e-7, (i, err)

    def check(self, m, i):
        y = np.empty(len(m))
        lib.scan(self.base, self.G, self.Z, self.C, i, len(m), np.ascontiguousarray(m), y)
        return y

    def save(self, name, g):
        np.savez(
            name,
            base=self.base,
            G=self.G,
            C=self.C,
            z=self.Z,
            g=self.G0.value,
            val=self.val,
            **{f"grid{i}": v for i, v in enumerate(g)},
            **{f"dual{i}": v for i, v in enumerate(self.dual) if v is not None},
        )

    def separate(self, i, n):
        if i >= 13:
            s = (
                np.linspace(sqrt(self.h * self.s) if i == 14 else 0, sqrt(self.limit), self.d * 70)
                ** 2
            )
            x, y = peaks(s if i == 14 else -s[::-1], lambda t: self.rays(t) @ self.Z)
            ok = x >= self.h * self.s if i == 14 else x <= 0
            return x[ok], y[ok]
        if 9 <= i < 12:
            if i == 10 and self.l >= self.h / 4:
                return np.empty((0, 3)), np.empty(0)
            a, b = self.intv[i - 9]

            def mat(t):
                return np.stack([t, t * 0, t * 0], axis=1)

            x, y = peaks(np.linspace(a, b, 4511), lambda t: self.check(mat(t), i))
            ok = (x >= a) & (x <= b)
            return mat(x[ok]), y[ok]

        def f(X):
            return self.check(self.coord(X, i), i)

        w = mesh(*([cheb(n)] * 3))
        v = f(w).reshape(n, n, n)
        # Interior and boundary optima
        o = np.flatnonzero(v >= ndimage.maximum_filter(v, size=3))
        o = o[np.argsort(-v.ravel()[o])]
        x = w[o[:230]]
        y = f(x)
        for j in range(22):
            h = 0.04 * 0.61**j
            for k in range(3):
                p = x.copy()
                m = x.copy()
                p[:, k] = np.minimum(1, p[:, k] + h)
                m[:, k] = np.maximum(0, m[:, k] - h)
                a, b = f(np.vstack([p, m])).reshape(2, -1)
                t = x.copy()
                t[:, k] = np.clip(
                    t[:, k]
                    + h * np.clip(0.5 * (b - a) / np.minimum(a + b - 2 * y, -1.0e-80), -1, 1),
                    0,
                    1,
                )
                for u, z in [(t, f(t)), (p, a), (m, b)]:
                    ok = z > y
                    x[ok] = u[ok]
                    y[ok] = z[ok]
        if os.getenv("REFINE"):
            for j in np.argsort(-y)[: int(os.getenv("REFINE"))]:
                p = x[j]
                A = np.vstack([p, p[None, :] + np.diag(np.where(p < 0.5, 0.008, -0.008))])
                res = minimize(
                    lambda t: -f(t[None, :])[0] * 1000,
                    p,
                    method="Nelder-Mead",
                    bounds=[(0, 1)] * 3,
                    options={"initial_simplex": A, "maxiter": 98, "fatol": 1.0e-11, "xatol": 3e-7},
                )
                if -res.fun > y[j] * 1000:
                    x[j] = res.x
                    y[j] = -res.fun * 0.001
        u = self.coord(x, i)
        if i == 1:
            u[:, :2] = np.sort(u[:, :2], axis=1)

        if i == 3:
            u = np.sort(u, axis=1)
        return u, y

    def run(self, n, name):
        g = self.grid(n)
        if os.getenv("INIT"):
            A = np.load(os.getenv("INIT") + ".npz")
            for i in range(15):
                z = A[f"grid{i}"]
                if i < 9 and os.getenv("TRIM"):
                    z = z[A[f"dual{i}"] > fl("TRIM", 1.0e-7)]
                g[i] = np.unique(np.concatenate([g[i], z]), axis=0)
        st = time()
        for j in range(int(fl("IT", 14))):
            print("start", j, round(time() - st, 2), list(map(len, g)), flush=True)
            self.solve(g)
            print("solve", j, round(time() - st, 2), self.val, flush=True)
            self.save(name, g)
            out = [self.separate(i, int(fl("DENSE", 31))) for i in range(15)]
            print(
                "errs",
                j,
                round(time() - st, 2),
                *[float("%.3g" % np.max(y, initial=-1)) for x, y in out],
                flush=True,
            )
            if all(np.max(y, initial=-1) < -1.0e-9 for x, y in out):
                return
            for i, (x, y) in enumerate(out):
                tol = self.ep[i] if i < 13 else self.tr
                idx = np.where(y >= -0.4 * tol)[0]
                idx = idx[np.argsort(-y[idx])]
                if i < 9:
                    _, ix = np.unique(x[idx].round(5), axis=0, return_index=True)
                    idx = idx[ix]
                g[i] = np.unique(np.concatenate([g[i], x[idx].round(12)]), axis=0)


if __name__ == "__main__":
    l, h = map(float, sys.argv[1:3])
    k, K, p, d, s, n = map(int, sys.argv[3:9])
    Fit(l, h, k, K, p, d, s).run(n, sys.argv[9])
