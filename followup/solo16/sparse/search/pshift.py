"""All parity-short lines, with cyclic sums on all reduced triangles."""

from star_search import Star, Model, np, cp, N, angle, cheb
from math import comb
from partner_search import peaks
from itertools import combinations_with_replacement
import os, json, time, sys
import ctypes
from pathlib import Path
from scipy import ndimage

lib = ctypes.CDLL(str(Path(__file__).with_name("kdy.so")))
real = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
lib.scan.argtypes = [ctypes.c_int] * 6 + [
    ctypes.c_double,
    real,
    real,
    real,
    ctypes.c_int,
    ctypes.c_int,
    real,
    real,
]
lib.scan.restype = None
from functools import lru_cache


@lru_cache(None)
def sampling(n, small):
    r = 1 + cheb(n)
    v = cheb((n + 1) // 2)
    if small:
        ix = np.array(list(combinations_with_replacement(range(n), 3)))
        return r[ix], ix, (n, n, n)
    i, j = np.triu_indices(n)
    ix = np.c_[np.repeat(i, len(v)), np.repeat(j, len(v)), np.tile(np.arange(len(v)), len(i))]
    return np.c_[r[ix[:, 0]], r[ix[:, 1]], v[ix[:, 2]]], ix, (n, n, len(v))


def keep(x, y, t):
    ok = np.argsort(y)[::-1]
    inds = []
    used = set()
    for i in ok:
        if y[i] < t:
            break
        a = tuple(np.round(x[i] * 20000).astype(int).reshape(-1))
        if a in used:
            continue
        used.add(a)
        inds.append(i)
    return np.round(x[inds], 12)


def chain(A):
    return np.unique(np.array(A), axis=0)


def cart(x, d):
    return np.array(list(combinations_with_replacement(x, d)), dtype=float)


class Cyc(Star):
    def __init__(self, tau=0.3, k=6, p=5, d=39, nd=3, taper=1, tail=1):
        super().__init__(1.0, p, k, d, tau, nd)
        self.taper = taper
        self.tail = tail
        self.expo = 1
        self.cut = 2.0
        self.scale.extend([4.0] * 9)

    def pol(self, s):
        return super().pol(s) * np.maximum(0.0, 2 - s[:, None]) ** self.taper

    def geom(self, s):
        A = self.pol(s) * (s <= 2.0 + 1.0e-10)[:, None]
        return A, np.tile(
            (A[:, :, None] * A[:, None, :]).reshape(len(s), self.k**2) * 0.5, (1, self.p + 1)
        )

    def initialize(self):
        self.zplus = cp.Variable(self.d + 1)
        self.zminus = cp.Variable(self.d + 1)
        self.gap = float(os.getenv("GAP", ".6"))
        self.full = float(os.getenv("FULL", ".8"))
        self.mode = "count"
        self.h = float(os.getenv("H", ".2"))
        self.q = float(os.getenv("Q", "1"))
        self.u0 = float(os.getenv("WIDTH", ".16"))
        self.a0 = float(os.getenv("HARM", 0))
        self.price = float(
            os.getenv(
                "PRICE",
                {
                    "loss": 1.0,
                    "count": 1.0,
                    "upper": 1.0,
                    "exc": 35.0,
                    "harm": 1.0,
                    "err": 0.001,
                    "cos": 0.001,
                    "energy": 0.001,
                    "comb": 0.001,
                    "dist": 0.003,
                }[self.mode],
            )
        )
        self.mu = float(os.getenv("MU", "0"))

    def ramp(self, r):
        return np.maximum(0.0, 1.0 - (r - 1) / self.h) ** self.q

    def one(self, r):
        w = self.ramp(r)
        if self.mode in ("count", "loss"):
            return -self.price * w
        if self.mode == "upper":
            return self.price * w
        if self.mode == "exc":
            return self.price * w * (r - 1)
        if self.mode in ("harm", "comb", "energy"):
            return self.price * (w * w * 2159 / 3072 * self.a0 - self.mu * w)
        return -self.price * self.mu * w

    def two(self, r, s, a):
        # norm 4 normalization for the stability tests.
        if self.mode not in ("err", "cos", "energy", "dist", "harm", "comb"):
            return 0.0
        t = 2 * (r + s - a)
        v = t - np.rint(t)
        err = np.zeros_like(v)
        if self.mode in ("err", "comb"):
            err = np.minimum(1.0, (v / self.u0) ** 2)
        if self.mode == "dist":
            err = v**2
        if self.mode in ("cos", "energy"):
            err = 2 * np.sin(np.pi * t) ** 2
        if self.mode in ("harm", "comb", "energy"):
            y = t * t / (r * s)
            err += self.a0 * (y * (y - 1) * (y - 4) / 4096 - 1 / 3072)
        return 2 * self.price * err * self.ramp(r) * self.ramp(s)

    def tc(self, p, small):
        r, s, a = p.T
        if small:
            return self.two(r, s, a) + self.two(s, a, r) + self.two(a, r, s)
        return (
            self.two(r, s, 2 + (r + s - 2) * a) / np.maximum(0.05, (2 - r) * (2 - s)) ** self.taper
        )

    def angular(self, r, s, t, raw=False):
        f = super().pol if raw else self.pol
        a = f(r)
        b = f(s)
        return (
            angle(t, self.p)[:, :, None, None] * a[:, None, :, None] * b[:, None, None, :]
        ).reshape(len(r), -1)

    def pairdata(self, data):
        r, s, a = data.T
        t = (r + s - a) / (2 * np.sqrt(r * s))
        b = 2 * (r + s) - a
        W = np.zeros((len(a), self.nw))
        u = b <= 2 + self.tau
        W[u, 3:] = -self.coef(a[u]) * self.chi(b[u])[:, None]
        return W, self.angular(r, s, t), self.radial(b)

    def triangles(self, x):
        return tuple(sum(a) for a in zip(*(self.pairdata(np.roll(x, i, axis=1)) for i in range(3))))

    def above(self, x):
        # a=|x-y|^2=2+(r+s-2)*v from 2 to r+s
        r, s, v = x.T
        t = (1.0 - v) * (r + s - 2) / (2 * np.sqrt(r * s))
        a = 2.0 + v * (r + s - 2)
        b = 2 * (r + s) - a
        return self.chi(a) * self.chi(b) / np.maximum(
            0.05, (2 - r) * (2 - s)
        ) ** self.taper, self.angular(r, s, t, True)

    def tell(self, x):
        Z = np.zeros(len(x))
        return Z

    def solve(self, g):
        tri, above, Y, U, X = g
        P, M = self.zplus, self.zminus
        F = (P + M) * 0.5
        G = (P - M) * 0.5
        J = self.z
        c = self.sig @ F
        cons = [c >= 0, self.b >= 0] + [
            v >> float(os.getenv("EIG", 2.0e-8)) * np.eye(v.shape[0]) for v in self.M
        ]
        W, K, H = self.triangles(tri)
        w, k = self.above(above)
        R0 = self.radial(U)
        A, D = self.geom(Y)
        R = self.radial(Y)
        sc = np.maximum(1, np.max(abs(R), axis=1)) ** -0.5
        eps = float(os.getenv("RE", "1.e-7"))
        j = np.arange(1, self.K + 1)

        def spec(h):
            return self.rays(np.r_[X[X <= -h * np.pi**2], -h * np.pi**2])

        Hr = self.rays(np.r_[X[X > 0], 16 * U, np.linspace(32.0, 32.1, 51)])
        cons.extend(
            [
                spec(self.gap) @ G <= -eps,
                spec(self.full) @ F <= -eps,
                self.rays(X[X >= self.r * 16 - 1.0e-11]) @ J <= -eps,
                R0 @ J - self.b[1] * self.chi(U) <= -5.0e-7,
                (W @ self.b + K @ self.G + H @ J) * 100 <= -float(os.getenv("TE", "8.e-6")),
                (w * self.b[2] + k @ self.G) * 100 <= -float(os.getenv("AE", "6.e-6")),
                j * self.b[1] - (j * (j - 1) * 0.5) * self.b[2] <= self.b[0] - 3.0e-7,
                cp.abs(J) <= 25.0,
                J[-1] >= eps,
                M[-1] >= J[-1] + eps,
                P[-1] >= M[-1] + eps,
            ]
        )
        mask = Y >= 2 - self.tau - 1.0e-11
        arr = self.bycount(Y[mask]).reshape(-1, self.nw)
        for i, z in enumerate([P, M]):
            S = R @ z + A @ self.aux + D @ self.G - 2 * i * self.price * self.ramp(Y)
            cons.extend(
                [
                    Hr @ (z - J) <= -eps,
                    cp.multiply(sc, S - self.b[0]) <= -2.0e-6,
                    cp.hstack([S[mask]] * len(j)) - arr @ self.b <= -2.0e-6,
                ]
            )
        obj = (
            cp.sum(P)
            + self.b[0]
            + self.G0 / (2 * N)
            - (np.pi / 2) ** 8 * c / float(os.getenv("DC", "16.10"))
        )
        prob = cp.Problem(cp.Minimize(obj), cons)
        import blkcvx

        result = prob.solve(
            solver="CVXOPT",
            kktsolver=blkcvx.setup,
            verbose=bool(int(os.getenv("DEBUG", "0"))),
            max_iters=150,
            feastol=float(os.getenv("TOL", ".01")),
            abstol=float(os.getenv("ABSTOL", "1.e-7")),
            reltol=1.0e-8,
            refinement=int(os.getenv("REF", "1")),
        )
        if self.z.value is None:
            return
        self.duals = [np.zeros(1)] * 7
        return result * N / self.price

    def grid(self, m):
        r = 1 + cheb(m)
        P = cart(r, 3)
        v = cart(r, 2)
        B = np.vstack([np.c_[v, np.full(len(v), q)] for q in cheb(7)])
        Y = chain(np.r_[np.linspace(1.0, 2.0, 170), 2.0 - cheb(40) * self.tau, 2.0 - self.tau])
        U = np.linspace(2.0, 2.0 + self.tau, 51)
        X = self.makegrid(4, 4, 50)[2]
        return P, B, Y, U, X

    def check(self, x, small=False):
        arr = np.empty(len(x))
        lib.scan(
            self.k,
            self.p,
            self.d,
            self.nd,
            self.taper,
            self.tail,
            self.tau,
            *self.params,
            int(small),
            len(x),
            np.ascontiguousarray(x, dtype=float),
            arr,
        )
        return arr + self.tc(x, small)

    def points(self, n, small):
        self.params = [np.ascontiguousarray(y.value) for y in (self.G, self.b, self.z)]
        p, ix, shape = sampling(n, small)
        g = self.check(p, small)
        L = np.array([1.0, 1.0, float(small)])
        full = np.full(shape, -np.inf)
        full[tuple(ix.T)] = g
        local = g >= ndimage.maximum_filter(full, size=3)[tuple(ix.T)]
        i = np.where(local)[0]
        i = i[np.argsort(-g[i])[:400]]
        f = g[i]
        p = p[i]
        for j in range(23):
            w = 0.016 * (0.66**j)
            for k in range(3):
                u, v = p.copy(), p.copy()
                u[:, k] = np.maximum(L[k], p[:, k] - w)
                v[:, k] = np.minimum(L[k] + 1, p[:, k] + w)
                l, r = self.check(np.vstack([u, v]), small).reshape(2, -1)
                t = p.copy()
                t[:, k] += w * np.clip(
                    (l - r) * 0.5 / np.minimum(l + r - 2 * f, -1.0e-30), -1.0, 1.0
                )
                t[:, k] = np.clip(t[:, k], L[k], L[k] + 1.0)
                h = self.check(t, small)
                for x, y in [(u, l), (v, r), (t, h)]:
                    mask = y > f
                    p[mask] = x[mask]
                    f[mask] = y[mask]
        p[:, : 2 + small] = np.sort(p[:, : 2 + small], axis=1)
        return p, f

    def robust(self, small):
        n = int(os.getenv("DENSE", 92))
        d, e = map(np.concatenate, zip(*(self.points(k, small) for k in (n - 17, n, n + 27))))
        return d, e

    def separate(self):
        lo = -(np.linspace(0, np.sqrt(self.limit), self.d * 70) ** 2)
        hi = np.linspace(np.sqrt(self.r * 16), np.sqrt(self.limit), self.d * 70) ** 2

        P, M = self.zplus.value, self.zminus.value
        F = (P + M) * 0.5
        G = (P - M) * 0.5
        J = self.z.value
        X = []
        U = []
        Y = []

        def record(grid, fun, out):
            x = peaks(grid, fun)[0]
            x = x[(x >= grid[0]) & (x <= grid[-1])]
            out.append((x, fun(x)))

        for h, z in [(self.gap, G), (self.full, F)]:
            v = -h * np.pi**2
            record(np.r_[lo[lo < v][::-1], v], lambda x: self.rays(x) @ z, X)
        record(hi, lambda x: self.rays(x) @ J, X)
        record(
            np.linspace(2.0, self.r, 1001),
            lambda x: self.radial(x) @ J - self.b.value[1] * self.chi(x),
            U,
        )
        for i, z in enumerate([P, M]):
            record(
                np.r_[np.linspace(32, self.r * 16, 2001, endpoint=False), hi],
                lambda x: self.rays(x) @ (z - J),
                X,
            )

            def f(y):
                A, D = self.geom(y)
                v = (
                    self.radial(y) @ z
                    + A @ self.aux.value
                    + D @ self.G.value
                    - 2 * i * self.price * self.ramp(y)
                    - self.b.value[0]
                )
                mask = y >= 2.0 - self.tau - 1.0e-11
                if np.any(mask):
                    v[mask] += self.b.value[0] - np.min(
                        self.bycount(y[mask]) @ self.b.value, axis=0
                    )
                return v

            record(np.linspace(1.0, 2.0, 6001), f, Y)
        return [self.robust(True), self.robust(False)] + [
            tuple(map(np.concatenate, zip(*q))) for q in (Y, U, X)
        ]


def run(m, steps=25, save=None):
    m.initialize()
    g = m.grid(int(os.getenv("GRID", 10)))
    start = time.time()
    if "INIT" in os.environ:
        f = np.load(os.getenv("INIT") + ".npz")
        g = tuple(f[k] for k in ("P", "B", "Y", "U", "X"))
        g = (g[0], g[1], chain(np.r_[g[2], 1 + m.h]), *g[3:])
    for i in range(steps):
        val = m.solve(g)
        if val is None:
            print("Solver failed")
            return
        print("solve", round(time.time() - start, 2), val, flush=True)
        ext = m.separate()
        print(
            i,
            round(time.time() - start, 1),
            len(g[0]),
            len(g[1]),
            round(val, 11),
            [float("%.3g" % y.max()) for x, y in ext],
            flush=True,
        )
        print("maxima", *(np.round(x[y.argmax()], 5) for x, y in ext[:2]), flush=True)
        if save:
            np.savez(
                save,
                zp=m.zplus.value,
                zm=m.zminus.value,
                gap=m.gap,
                full=m.full,
                z=m.z.value,
                b=m.b.value,
                G=m.G.value,
                aux=m.aux.value,
                G0=m.G0.value,
                P=g[0],
                B=g[1],
                Y=g[2],
                U=g[3],
                X=g[4],
                dP=m.duals[3],
                dB=m.duals[4],
                dY=m.duals[1],
                dX=m.duals[0],
                val=val,
            )
        inds = [
            keep(x, y, v) for (x, y), v in zip(ext, [-1.4e-8, -1.0e-8, -1.0e-7, -1.0e-7, -1.0e-8])
        ]
        g = tuple(chain(np.concatenate([a, b])) for a, b in zip(g, inds))
        if not any(map(len, inds)):
            break


if __name__ == "__main__":
    d, p, k, tau, taper, tail, save = sys.argv[1:8]
    run(
        Cyc(float(tau), int(k), int(p), int(d), 3, int(taper), int(tail)),
        int(os.getenv("IT", "18")),
        save,
    )
