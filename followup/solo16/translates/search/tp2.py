"""Experimental SDP for two-periodic packings L and C=t+L of minimum two.
Each parity class of C is one class modulo 2L without identifying signs."""

from search import Cyc, peaks, cp, angle, cheb, keep, chain, cart
import numpy as np
from math import comb
from pathlib import Path
import os, json, time, sys, ctypes
from scipy import ndimage

N = 65535


def weights(t, p):
    z = [np.ones_like(t), t]
    for j in range(1, 2 * p):
        z.append(((2 * j + 14) * t * z[-1] - j * z[-2]) / (j + 14))
    return np.array(z).T


def vec(a):
    return cp.reshape(a, (a.size,), order="C")


def peak(x, f):
    u, v = peaks(x, f)
    return u[(u >= x[0]) & (u <= x[-1])]


class Model2(Cyc):
    def __init__(self, beta=0, d=39, k=4, p=5, tau=0.29, tail=2):
        super().__init__(tau, k, p, d, 3, 1, tail)
        self.beta = beta
        self.z = [cp.Variable(d + 1) for i in range(3)]
        self.poly = float(os.getenv("POLY", "3"))
        self.band = float(os.getenv("BAND", "2"))
        self.b = [cp.Variable(self.nw) for i in range(2)]
        scale = np.r_[0.001, 0.01, 0.17, 0.35, 1.3, 1.5, 2.0, 2.0, np.full(30, 2.0)]
        self.M = [
            cp.Variable((j, j), symmetric=True)
            for j in [2 * k + 1] + [k if i % 2 else 2 * k for i in range(1, 2 * p + 1)]
        ]
        G = [
            m[-(k if i % 2 else 2 * k) :, -(k if i % 2 else 2 * k) :] * scale[i]
            for i, m in enumerate(self.M)
        ]
        self.G = [cp.hstack([vec(m[:k, l * k : l * k + k]) for m in G[::2]]) for l in range(2)]
        self.G.append(cp.hstack([vec(m[-k:, -k:]) for m in G]))
        self.G0 = self.M[0][0, 0] * (self.center**2)
        self.aux = [
            self.M[0][0, 1 + i * k : 1 + (i + 1) * k] * np.sqrt(scale[0]) * self.center
            for i in range(2)
        ]

    def singles(self, s, i):
        A, D = self.geom(s)
        if i:
            D = np.tile(D[:, : self.k**2], (1, 2 * self.p + 1))
        z = self.z[i]
        b = self.b[i]
        return self.radial(s) @ z / (1 + i) + A @ self.aux[i] + D @ self.G[i * 2] - b[0]

    def objective2(self):
        return cp.sum(self.z[0]) + self.b[0][0] + self.b[1][0] * (1 + 1 / N) + self.G0 / (2 * N)

    def Tpair(self, r, s, a, c):
        # c=0 LL or 1 LC
        t = (r + s - a) / (2 * np.sqrt(r * s))
        h = 2 * (r + s) - a
        W = np.zeros((len(a), self.nw))
        m = h <= self.r
        W[m, 3:] = -self.coef(a[m]) * self.chi(h[m])[:, None]
        return W, self.angular(r, s, t), self.radial(h) / (1 + c)

    def cc(self, r, s, t, raw):
        A = self.pol(r) if not raw else super(Cyc, self).pol(r)
        B = self.pol(s) if not raw else super(Cyc, self).pol(s)
        return (
            weights(t, self.p)[:, :, None, None] * A[:, None, :, None] * B[:, None, None, :]
        ).reshape(len(r), -1)

    def block(self, x, i):
        r, s, a = x.T
        if i == 0:
            w, k, f = self.triangles(x)
            return w @ self.b[0] + k @ self.G[0] + f @ self.z[0]
        if i == 1:
            # lengths C, C, L
            w, k, f = [u + v for u, v in zip(self.Tpair(a, r, s, 1), self.Tpair(a, s, r, 1))]
            t = (r + s - a) / (2 * np.sqrt(r * s))
            return (
                w @ self.b[1] + k @ self.G[1] + f @ self.z[1] + self.cc(r, s, t, False) @ self.G[2]
            )
        if i in (2, 3):
            w, k = self.above(x)
            return w * self.b[i - 2][2] + k @ self.G[i - 2]
        if i == 4:
            lo = np.maximum(-1, (self.beta - r - s) / (2 * np.sqrt(r * s)))
            hi = (r + s - 2) / (2 * np.sqrt(r * s))
            return self.cc(r, s, lo + (hi - lo) * a, True) @ self.G[2]
        raise ValueError(i)

    def solve(self, g):
        t = time.time()
        blocks, Y, U, X = g
        z = self.z
        cons = (
            [self.sig @ (z[0] + z[1] + z[2]) == 2]
            + [b >= 0 for b in self.b]
            + [v >> float(os.getenv("EIG", "3e-8")) * np.eye(v.shape[0]) for v in self.M]
        )
        sc = np.maximum(1, np.max(abs(self.radial(Y)), axis=1)) ** -0.5
        for i, b in enumerate(self.b):
            v = X[X <= 0]
            u = X[X > 0]
            cons.extend(
                [
                    self.rays(u[u >= 16 * self.r]) @ z[i] <= -1e-7,
                    self.rays(v) @ (z[0] + z[2] + (-1) ** i * z[1]) <= -1.0e-7,
                    cp.multiply(sc, self.singles(Y, i)) <= -1.0e-6,
                    self.radial(U) @ z[i] / (1 + i) - b[1] * self.chi(U) <= -5.0e-7,
                ]
            )
            j = np.arange(1, self.K + 1)
            s = Y[(Y >= 2 - self.tau - 1.0e-11) & (Y <= 2 + 1.0e-11)]
            arr = self.bycount(s).reshape(-1, self.nw)
            cons.extend(
                [
                    j * b[1] - (j * (j - 1) * 0.5) * b[2] <= b[0] - 3.0e-7,
                    cp.hstack([self.singles(s, i) + b[0]] * len(j)) - arr @ b <= -1.0e-6,
                ]
            )
        cons.extend(
            [self.rays(v) @ (z[0] - self.poly * z[2]) <= -1.0e-7, self.rays(u) @ z[2] <= -1.0e-7]
        )
        if self.poly < 3:
            for a in [-1, 1]:
                cons.append(self.rays(v) @ (z[0] + a * 0.5 * z[1] - z[2]) <= -1.0e-7)
        for i, x in enumerate(blocks):
            cons.append(self.block(x, i) * 100 <= -float(os.getenv("TE", "3e-6")))
        cost = self.objective2()
        prob = cp.Problem(cp.Minimize(cost), cons)
        sol = prob.solve(
            solver="CLARABEL",
            tol_gap_abs=1.0e-8,
            tol_gap_rel=1.0e-8,
            tol_feas=2.0e-10,
            max_iter=150,
            verbose=False,
            static_regularization_constant=1.0e-9,
            iterative_refinement_max_iter=8,
        )
        self.duals = [c.dual_value for c in cons[-len(blocks) :]]
        return None if self.z[0].value is None else sol * 256 / 40320

    def grid2(self, m):
        P, B, Y, U, X = self.grid(m)
        r = 1 + cheb(m)
        a = cart(r, 2)
        T = np.concatenate([np.c_[a, np.full(len(a), q)] for q in r])
        V = np.concatenate(
            [
                np.c_[u, v, np.tile(cheb(5), len(u) // 5)]
                for u, v in [(np.repeat(np.repeat(r, m), 5), np.repeat(np.tile(r, m), 5))]
            ]
        )
        return (
            [P, T, B, V, np.vstack([np.c_[a, np.full(len(a), q)] for q in cheb(15)])],
            Y[::3].tolist() + [2 - self.tau, 2.0],
            U[::2],
            chain(np.r_[X, np.linspace(16 * self.beta, self.r * 16, 100)]),
        )

    def separate2(self, g):
        params = tuple([np.ascontiguousarray(y.value) for y in A] for A in [self.G, self.b, self.z])
        self.params = params
        A, B, Z = params
        lo = -(np.linspace(0, np.sqrt(self.limit), self.d * 60) ** 2)
        hi = np.linspace(np.sqrt(self.r * 16), np.sqrt(self.limit), self.d * 60) ** 2
        lists = [[], [], []]
        for i in range(2):

            def rt(x):
                return self.rays(x) @ (Z[0] + Z[2] + (-1) ** i * Z[1])

            def ht(x):
                return self.rays(x) @ Z[i]

            def f(x):
                D, E = self.geom(x)
                if i:
                    E = np.tile(E[:, : self.k**2], (1, 2 * self.p + 1))
                y = self.radial(x) @ Z[i] / (1 + i) + D @ self.aux[i].value + E @ A[i * 2] - B[i][0]
                mask = x >= 2 - self.tau
                if np.any(mask):
                    y[mask] += B[i][0] - np.min(self.bycount(x[mask]) @ B[i], axis=0)
                return y

            def h(x):
                return self.radial(x) @ Z[i] / (1 + i) - B[i][1] * self.chi(x)

            for jl, R, fn in [
                (0, np.linspace(1.0, 2.0, 4501), f),
                (1, np.linspace(2.0, self.r, 1001), h),
                (2, lo[::-1], rt),
                (2, hi, ht),
            ]:
                x = peak(R, fn)
                t = fn(x)
                lists[jl].append((x, t))
        funcs = [Z[0] - self.poly * Z[2]]
        if self.poly < 3:
            funcs.extend([Z[0] + a * 0.5 * Z[1] - Z[2] for a in (-1, 1)])
        for ff in funcs + [Z[2]]:
            R = lo[::-1] if ff is not None else hi

            def eval2(x):
                return self.rays(x) @ ff

            if np.array_equal(ff, Z[2]):
                R = np.linspace(np.sqrt(self.beta * 16), np.sqrt(self.limit), self.d * 60) ** 2
            x = peak(R, eval2)
            lists[2].append((x, eval2(x)))
        ret = [tuple(map(np.concatenate, zip(*s))) for s in lists]
        return [self.points2(i, int(os.getenv("DENSE", "45"))) for i in range(5)], ret

    def check2(self, x, i):
        G, b, z = self.params
        c = i % 2
        y = np.empty(len(x))
        LIB.scan(
            self.k,
            self.p,
            self.d,
            self.nd,
            self.tail,
            self.tau,
            self.beta,
            G[c],
            G[2],
            b[c],
            z[c],
            i,
            len(x),
            np.ascontiguousarray(x, dtype=float),
            y,
        )
        return y

    def points2(self, i, n):
        shape = (n, n, n if i in (0, 1, 4) else n // 2 + 1)
        ix = np.indices(shape).reshape(3, -1).T
        if i != 3:
            ix = ix[ix[:, 0] <= ix[:, 1]]
        if i == 0:
            ix = ix[ix[:, 1] <= ix[:, 2]]
        L = np.r_[1.0, 1.0, float(i < 2)]
        p = L + np.stack([cheb(m)[v] for m, v in zip(shape, ix.T)], axis=1)
        y = self.check2(p, i)
        if os.getenv("SELF"):
            assert np.max(abs(y[::7] - self.block(p[::7], i).value)) < 1.0e-10
        full = np.full(shape, -np.inf)
        full[tuple(ix.T)] = y
        ii = np.where(y >= ndimage.maximum_filter(full, size=3)[tuple(ix.T)])[0]
        ii = ii[np.argsort(-y[ii])[:220]]
        f = y[ii]
        p = p[ii]
        for j in range(19):
            w = 0.03 * (0.61**j)
            for k in range(3):
                u, v = p.copy(), p.copy()
                u[:, k] = np.maximum(L[k], p[:, k] - w)
                v[:, k] = np.minimum(L[k] + 1, p[:, k] + w)
                l, r = self.check2(np.vstack([u, v]), i).reshape(2, -1)
                t = p.copy()
                t[:, k] += w * np.clip(
                    (l - r) * 0.5 / np.minimum(l + r - 2 * f, -1.0e-30), -1.0, 1.0
                )
                t[:, k] = np.clip(t[:, k], L[k], L[k] + 1)
                h = self.check2(t, i)
                for x, y in [(u, l), (v, r), (t, h)]:
                    a = y > f
                    p[a] = x[a]
                    f[a] = y[a]
        if i != 3:
            p[:, : 2 + (i == 0)] = np.sort(p[:, : 2 + (i == 0)], axis=1)
        return p, f


LIB = ctypes.CDLL(str(Path(__file__).with_name("tp.so")))
real = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
LIB.scan.argtypes = (
    [ctypes.c_int] * 5 + [ctypes.c_double] * 2 + [real] * 4 + [ctypes.c_int] * 2 + [real] * 2
)
LIB.scan.restype = None


def run(m, name, steps):
    start = time.time()
    x, Y, U, X = m.grid2(int(os.getenv("GRID", "6")))
    Y = chain(np.array(Y))
    if os.getenv("INIT"):
        f = np.load(os.getenv("INIT") + ".npz")
        x = [f["x%d" % i] for i in range(len(x))]
        Y, U, X = f["Y"], f["U"], chain(np.r_[f["X"], np.linspace(m.beta * 16, m.r * 16, 90)])
    for it in range(steps):
        g = x, Y, U, X
        val = m.solve(g)
        if val is None:
            return
        print("solve", it, round(time.time() - start, 1), val, list(map(len, x)), flush=True)
        a, b = m.separate2(g)
        print("max", *[float("%.3g" % t.max()) for _, t in a + b], flush=True)
        print(
            "budgets",
            *[np.round(v.value, 5) for v in m.b],
            "f0",
            sum(m.z[0].value),
            "g0",
            m.G0.value / (2 * N),
            flush=True,
        )
        print("worst", *[np.round(v[t.argmax()], 4) for v, t in a], flush=True)
        data = dict(
            z=[v.value for v in m.z],
            b=[v.value for v in m.b],
            aux=[v.value for v in m.aux],
            head=m.G0.value,
            Y=Y,
            U=U,
            X=X,
            val=val,
            beta=m.beta,
        )
        for i, v in enumerate(x):
            data["x%d" % i] = v
            data["dx%d" % i] = m.duals[i]
        for i, v in enumerate(m.G):
            data["G%d" % i] = v.value
        np.savez(name, **data)
        add = [keep(v, t, -1.0e-8) for v, t in a]
        ext = [v[t > -2.0e-8] for v, t in b]
        if not any(map(len, add + ext)):
            return
        x = [chain(np.vstack([v, u])) if len(u) else v for u, v in zip(add, x)]
        Y, U, X = [chain(np.r_[u, v]) for u, v in zip(ext, [Y, U, X])]


if __name__ == "__main__":
    beta, d, k, p, save = sys.argv[1:6]
    run(Model2(float(beta), int(d), int(k), int(p)), save, int(os.getenv("IT", "15")))
