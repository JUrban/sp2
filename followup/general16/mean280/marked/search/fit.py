"""Numerical fitting only. Gauss-Newton updates with inequality constraints."""

import numpy as np, sys, os


def gegen(x, d, n=16, b=1):
    y = [x * 0.0 + 1.0, x]
    for j in range(1, d):
        y.append(((2 * j + n - 2) * x * y[-1] - j * b * y[-2]) / (n - 2 + j))
    return np.stack(y[: d + 1], axis=-1)


def basis(x, d):
    t = (4 * x + 1) / 3
    y = [t * 0 + 1, t]
    for j in range(1, d):
        y.append(2 * t * y[-1] - y[-2])
    return np.stack(y[: d + 1], axis=-1)


class Model:
    def __init__(self, d, mode=1, l=16, H=0.10, r=1):
        self.d = d
        self.l = l
        assert mode == 0
        self.R = np.empty((0, 4))
        self.np = l + len(self.R)
        self.blocks = [d + 2] + list(range(d, 0, -1))
        self.w = H
        self.exp = r
        self.N = int(os.getenv("NUM", 6999))
        self.sc = np.array([0.003, 0.002, 0.003, 0.006, 0.010, 0.02] + [0.05] * max(0, d - 5))[
            : d + 1
        ]
        self.h = 500
        self.scale = np.r_[np.full(l, 500.0), np.ones(len(self.R)) * 0.1]
        self.total = self.np + sum(j * j for j in self.blocks)


def caps(a, c, t):
    j = np.arange(1, 16, dtype=float)
    nodes = (2 * a * a * j / (1 + (j - 1) * c)) - 1.0
    D = (c - a) ** 2 / (2 * (1 - c))
    Y = 2 * a * a / (c + D) - 1
    if t is None:
        return np.r_[nodes, Y, 1 / 3]
    L = 2 * a * a / (1 + t).clip(1.0e-20)
    cap1 = np.floor((1 - c) / (L - c).clip(1.0e-14) + 1.0e-9)
    s = np.maximum(0, (c - L + D) / (1 - L - D).clip(1.0e-10))
    f3 = 14 * (1 - s) * (2 + 15 * s) / (1 - 14 * s * s)
    f4 = 28 * (1 - s) * (1 + 16 * s) / (1 + 2 * s - 16 * s * s)
    cap = np.where(t >= Y - 1.0e-12, np.where(t <= 1 / 3, f3, f4), np.minimum(15, cap1))
    return cap.clip(0)


def decode(x):
    return np.where(x > 1, x - 2.0, x), x > 1


def encode(t, a):
    return t + 2 * (t >= a - 1.0e-11)


class Mark(Model):
    def __init__(self, d=6, l=12, mode=0, h=0, w=0, N=6999, ramp=0, alpha=0):
        super().__init__(d, mode, l)
        self.a = 0.5 - w / 8
        self.c = 1 - 2 / (4 + h)
        if h > 0:
            assert mode == 0
        self.N = N
        self.ramp = ramp
        self.alpha = alpha
        self.blocks = [j + 1 for j in self.blocks]
        self.scale = np.r_[self.scale, 0.02]
        self.np += 1
        self.total = self.np + sum(j * j for j in self.blocks)
        self.sc = np.array([0.003, 0.002, 0.003, 0.006, 0.010, 0.02] + [0.05] * max(0, d - 5))[
            : d + 1
        ]
        self.knots = caps(self.a, self.c, None)
        self.kn = np.unique(
            np.r_[
                np.linspace(self.knots[0], 0.25, 18),
                self.knots[:6],
                self.knots[10:16],
                -0.04,
                0.135,
                0.18,
                0.196,
                0.24,
                0.31,
                0.39,
                0.45,
                self.a,
            ]
        )
        self.nf = len(self.kn) + 1
        self.np += self.nf
        self.scale = np.r_[self.scale[:-1], np.ones(self.nf) * 0.003, 0.02]
        self.total = self.np + sum(j * j for j in self.blocks)

    def hat(self, t, m):
        x = t[..., None]
        y = self.kn
        b = np.concatenate([[1], np.diff(y)])
        h = np.minimum((x - y) / b + 1, 1 - (x - y) / np.roll(b, -1))
        return np.concatenate([h.clip(0) * (~m[..., None]), m[..., None]], axis=-1)

    def score(self, x):
        t, m = decode(x)
        if self.ramp < 0:
            return np.maximum(m, (-self.ramp) * np.maximum(0, 1 - (0.5 - t) / 0.16))
        if self.ramp:
            return np.clip(1 - (0.5 - t) / self.ramp, 0.0, 1.0)
        return m.astype(float)

    def pairs(self, x):
        t, m = decode(x)
        b = gegen(t, self.l)[:, 1:]
        p = np.empty((len(t), 0))
        terms = [
            np.column_stack(
                [b, p, self.hat(t, m) * caps(self.a, self.c, t)[:, None], -np.ones(len(t))]
            )
            * self.scale
        ]
        B = 1 - t**2
        y = basis(t, self.d)
        for k, r in enumerate(self.blocks):
            v = np.column_stack([m * 6, y[:, : r - 1]])
            if k == 0:
                v = np.column_stack([-np.ones(len(t)) * np.sqrt(self.h / self.sc[k]), v])
            Q = (v[:, :, None] * v[:, None, :]) * (B**k * self.sc[k])[:, None, None]
            if k == 0:
                Q[:, 0, 0] = 0
            terms.append(Q.reshape(len(t), -1))
        return np.column_stack(terms)

    def triple(self, X):
        t, m = decode(X)
        u = t[:, [1, 2, 0]]
        v = t[:, [2, 0, 1]]
        P = np.empty((*t.shape, 0))
        L = [
            np.column_stack(
                [
                    np.zeros((len(X), self.l)),
                    -P.mean(1),
                    -(self.hat(t, m) * (m[:, [1, 2, 0]] & m[:, [2, 0, 1]])[:, :, None]).mean(1),
                    np.zeros(len(X)),
                ]
            )
            * self.scale
        ]
        D = (1 - u * u) * (1 - v * v)
        G = gegen(t - u * v, self.d, 15, D)
        Y = np.concatenate([m[:, [1, 2, 0], None] * 6.0, basis(u, self.d)], axis=2)
        for k, j in enumerate(self.blocks):
            T = Y[:, :, :j]
            if k == 0:
                T = np.concatenate((np.zeros((*t.shape, 1)), Y), axis=2)
            W = T.transpose(0, 2, 1) @ (T[:, [1, 2, 0], :] * G[:, :, k, None]) / 3.0
            L.append(((W + W.transpose(0, 2, 1)) * 0.5 * self.sc[k]).reshape(len(X), -1))
        return np.column_stack(L)


import ctypes as ct
from pathlib import Path
from scipy.ndimage import maximum_filter
from numpy.polynomial.chebyshev import chebinterpolate
from scipy.special import comb
from time import perf_counter as clock

C = ct.CDLL(str(Path(__file__).with_name("bound_fast.so").resolve())).compute
p = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
C.argtypes = (
    [ct.c_int] * 3 + [p] * 3 + [ct.c_double, ct.c_int, ct.c_double, ct.c_int, p, p, ct.c_int]
)
C.restype = None
loc = ct.CDLL(str(Path(__file__).with_name("bound_fast.so").resolve())).locations
loc.argtypes = [ct.c_int, p, np.ctypeslib.ndpointer(np.int32), ct.c_int]
loc.restype = ct.c_int


def uniq(X, d=6):
    return X[np.sort(np.unique(np.round(X, d), axis=0, return_index=True)[1])]


def best(X, z, m, d=4):
    return uniq(X[np.argsort(-z)], d)[:m]


class Task(Mark):
    def __init__(self, d, mode=0, h=0, w=0, N=6999, ramp=0, l=12):
        super().__init__(d, l, mode, h, w, N, ramp, 1)
        self.mode = mode
        self.indices = np.r_[self.np, self.np + np.cumsum(np.array(self.blocks) ** 2)]
        self.hm = h
        self.wm = w
        self.knots = np.unique(
            np.r_[
                self.knots,
                self.kn,
                [-1.0, 0.5 - self.ramp if self.ramp > 0 else 0.34, self.a, 2 + self.a, 2 + self.c],
                (np.arange(-16, 9) / 16 if mode else []),
                (np.arange(-12, 7) / 12 if mode else []),
            ]
        )
        self.knots = self.knots[(self.knots <= self.a) | (self.knots >= 2 + self.a)]

    def triple2(self, X):
        return self.triple(X) * (self.N - 2) + self.pairs(X.ravel()).reshape(len(X), 3, -1).mean(1)

    def score2(self, X):
        return self.score(X).mean(1)

    def mats(self, z):
        return [z[i : i + j * j].reshape(j, j) for i, j in zip(self.indices, self.blocks)]

    def pack(self, p, R):
        return np.concatenate([p] + [a.reshape(-1) for a in R])

    def eval_compiled(self, z):
        mats = self.mats(z)
        mats[0] = mats[0][1:, 1:]
        M = np.concatenate([a.ravel() * c * (self.N - 2) for c, a in zip(self.sc, mats)])
        deg = max(2 * self.d, self.l)
        z0 = z.copy()
        z0[self.l : self.np - 1] = 0
        coef = [
            chebinterpolate(lambda u: self.pairs((3 * u - 1) * 0.25 + j) @ z0, deg) for j in (0, 2)
        ]
        da = (z * self.objective() * 0)[: self.np] + z[: self.np] * self.scale
        U = np.r_[
            coef[0],
            coef[1],
            self.a,
            self.c,
            self.ramp,
            len(self.kn),
            self.kn,
            da[-1 - self.nf : -1],
        ]
        P = np.ascontiguousarray(np.column_stack([self.R, da[self.l : self.l + len(self.R)]]))
        assert np.min(P[:, -1], initial=0) > -1.0e-10
        assert self.d <= 28
        return lambda n, t, out, steps: C(
            self.d, len(self.R), deg, U, P, M, 0.0, 0, float(self.N - 2), n, t, out, steps
        )

    def grid(self, n):
        return np.unique(
            np.r_[
                np.linspace(-1, self.a, n),
                self.knots,
                2 + np.linspace(self.a, self.c, 5 if n < 100 else 18),
                [self.a - 0.125 / j for j in (2, 4, 10, 20, 50, 100)],
                -1 + 0.3 / np.arange(1, 9),
            ]
        )

    def boundsurf(self, run, t, steps=21):
        u, v = np.triu_indices(len(t))
        x = t[u]
        y = t[v]
        a = np.where(x > 1, x - 2, x)
        b = np.where(y > 1, y - 2, y)
        d = np.sqrt(np.maximum(0, (1 - a * a) * (1 - b * b)))
        V = []
        for z in [a * b + d, a * b - d]:
            ok = z <= self.c
            g = np.column_stack([x[ok], y[ok], encode(z[ok].clip(-1, self.c), self.a)])
            V.append(np.sort(g, axis=1))
        pts = uniq(np.vstack(V), 8)
        out = np.column_stack([pts, np.zeros(len(pts))])
        run(len(pts), t, out, -1)
        ix = np.argsort(-out[:, 3])
        v1 = best(pts, out[:, 3], 54, 2)
        v2 = best(pts, out[:, 3], 47, 1)
        sel = uniq(np.vstack([v1, v2]), 6)
        out = np.column_stack([sel, np.zeros(len(sel))])
        run(len(out), t, out, -1 - steps)
        return out

    def search(self, z, n=60, limit=110, steps=12, trial=None, check=False):
        t = self.grid(n)
        b = len(t)
        start = clock()
        v = np.full((b, b, b), -1.0e13)
        run = self.eval_compiled(z)
        run(b, t, v, 0)
        t1 = clock()
        if check:
            ix = np.flatnonzero(v.ravel() > -1.0e11)
            r = np.random.RandomState(12).choice(ix, 750)
            X = t[np.stack(np.unravel_index(r, v.shape), axis=-1)]
            y = self.triple2(X) @ z + self.score2(X)
            print("grid err", abs(v.ravel()[r] - y).max())
        ind = np.empty(100000, dtype=np.int32)
        m = loc(b, v, ind, len(ind))
        assert m < len(ind)
        I = ind[:m]
        T = t[np.stack(np.unravel_index(I, v.shape), axis=-1)]
        T = best(T, v.ravel()[I], limit, 4)
        X = T[:48]
        if trial is not None:
            T = uniq(np.vstack([T, trial]))
        t2 = clock()
        V = np.column_stack([T, np.zeros(len(T))])
        run(len(T), t, V, steps)
        L = self.boundsurf(run, t, steps + 6)
        V = np.vstack([V, L])
        t3 = clock()
        Z = uniq(np.vstack([best(V[:, :3], V[:, 3], limit, 5), X, L[:30, :3], T[:45]]))
        if check:
            y = self.triple2(V[:, :3]) @ z + self.score2(V[:, :3])
            print(
                "refine err",
                np.max(abs(y - V[:, 3])),
                "gram",
                np.min(1 + 2 * decode(V[:, :3])[0].prod(1) - (decode(V[:, :3])[0] ** 2).sum(1)),
            )
        if check:
            print(
                "search", n, b, len(Z), v.max(), max(V[:, 3]), "time", t1 - start, t2 - t1, t3 - t2
            )
        return Z

    def pairsites(self, z, n=265):
        V = np.unique(np.r_[self.knots, self.grid(n)])
        y = self.pairs(V) @ z + self.score(V)
        h = V[(y == maximum_filter(y, size=3)) | np.isin(V, self.knots)]
        return np.unique(np.r_[V[np.argsort(-y)[:15]], h])

    def factor(self, z):
        L = []
        for A in self.mats(z):
            e, V = np.linalg.eigh(A)
            L.append(V * np.sqrt(e.clip(1.0e-11)))
        return self.pack(np.sqrt(z[: self.np].clip(1.0e-10)), L)

    def expand(self, y):
        return self.pack(y[: self.np] ** 2, [a @ a.T for a in self.mats(y)])

    def jac(self, A, y):
        L = []
        for i, j, Y in zip(self.indices, self.blocks, self.mats(y)):
            D = A[:, i : i + j * j].reshape(-1, j, j)
            L.append((D @ Y).reshape(len(A), j * j))
        return 2 * np.column_stack([A[:, : self.np] * y[: self.np], *L])

    def objective(self):
        c = np.zeros(self.total)
        c[: self.l] = self.h
        c[self.np] = self.h
        c[self.np - 1] = self.scale[-1] * (self.N - 1)
        return c

    def rates(self):
        p = np.r_[
            np.minimum(1, np.sqrt([comb(15 + j, j) / 7000 for j in range(1, self.l + 1)])),
            np.full(len(self.R), 0.7),
            np.full(self.nf, 0.44),
            0.6,
        ]
        a = []
        for k, r in enumerate(self.blocks):
            scale = min(1.0, np.sqrt(comb(15 + k, k) / 7000)) * np.sqrt(0.02 / self.sc[k])
            D = np.ones((r, r)) * scale
            D[int(k == 0)] *= 0.42
            if k == 0:
                D[0] = 0.4
            a.append(D)
        return self.pack(p, a)


def loadfile(s):
    v = np.load(s + ".npz")
    A = Task(
        int(v["d"]),
        int(v["mode"]),
        float(v["h"]),
        (0.5 - float(v["w"])) * 8,
        int(v["N"]),
        float(v["ramp"]),
    )
    return A, v


from fast import solve


def write(dest, obj, z, X, V, weights, y, mu):
    np.savez(
        dest,
        z=z,
        d=obj.d,
        mode=obj.mode,
        w=obj.a,
        h=obj.hm,
        N=obj.N,
        ramp=obj.ramp,
        V=V,
        X=X,
        mu=mu,
        nu=weights,
        b=obj.objective() @ z,
        fac=y,
    )


def run(src, dest, C=517, steps=80, rate=0.001, r=47, limit=110, target=-1, exponent=0.8):
    A, st = loadfile(src)
    K = 1.0e5
    h = A.objective()
    s = clock()
    It = 0
    V = st["V"]
    X = st["X"]
    z = st["z"]
    y = st["fac"] if "fac" in st else A.factor(z)
    z = A.expand(y)
    scale = A.rates()
    keep = int(os.getenv("KEEP", 330))
    oldx = None
    success = 0
    for i in range(steps + 1):
        extra = i % 8 == 6
        num = (r + (i * 7) % 29) + int(extra) * 21
        E = A.search(z, num, limit, 9 + int(extra) * 6, trial=oldx)
        X = uniq(np.vstack([X, E]), 6)
        V = np.unique(np.r_[V, A.pairsites(z)])
        nb = len(V)
        F = np.vstack([h, A.pairs(V), A.triple2(X)])
        v = F @ z + np.r_[-C, A.score(V), A.score2(X)]
        D = A.jac(F, y) * scale
        W = K / np.maximum(np.linalg.norm(D, axis=1), 0.6) ** exponent
        cost = v * W
        vix = 1 + nb
        less = cost[vix:].argmax()
        worst = cost.max()
        if i % 1 == 0:
            print(
                i,
                "time",
                round(clock() - s, 3),
                "K",
                round(v[0] + C, 6),
                "n",
                len(X),
                "pair",
                round(v[1:vix].max(), 8),
                "tri",
                round(v[vix:].max(), 8),
                "norm",
                round(worst, 6),
                np.round(X[less], 5),
                flush=True,
            )
        if i == steps:
            break
        dr, mx, p, Y, j = solve(
            D * (rate * W)[:, None], cost, tol=3.0e-9, steps=7, floor=target, limit=435
        )
        tot = dr @ dr
        d = dr * rate * scale
        a1 = 1.0
        nl = F @ A.expand(d) * W
        while a1 > 1.0e-6:
            test = (1 - a1) * cost + a1 * (p + a1 * nl)
            if test.max() < worst - 0.10 * a1 * (worst - mx) and a1 * abs(Y @ nl) < 0.8 * tot:
                break
            a1 *= 0.685
        if worst < target:
            a1 = 0
        print(
            " step",
            j,
            "pred",
            round(mx, 6),
            "test",
            round(test.max(), 6),
            "rate",
            round(a1, 6),
            "norm",
            round(tot, 5),
            "nl",
            round(Y @ nl, 6),
            "Y",
            round(Y.sum(), 6),
            flush=True,
        )
        if i % 5 == 0 or i + 1 == steps or worst < 1.0:
            write(dest, A, z, X, V, Y[vix:], y, Y[1:vix])
        success = success + 1 if worst < target + 0.00015 else 0
        if success >= 8:
            break
        y += a1 * d
        z = A.expand(y)
        oldx = best(X, Y[vix:], 40, 4)
        X = uniq(np.vstack([best(X, test[vix:], 95, 5), best(X, Y[vix:], keep, 6)]), 6)
        V = np.sort(
            np.unique(
                np.r_[V[np.argsort(-Y[1:vix])[:24]], V[np.argsort(-test[1:vix])[:16]], A.knots]
            )
        )


if __name__ == "__main__":
    types = [str, str, float, int, float, int, int, float, float]
    run(*[g(x) for g, x in zip(types, sys.argv[1:])])
