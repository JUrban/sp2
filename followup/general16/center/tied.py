"""Numerical pilot for two translates via the centered lattice. No certified output."""

from partner_search import angle, cheb, peaks, lag, np, cp, N
from math import comb
from scipy import ndimage
import sys, time, os
from itertools import product
from functools import lru_cache

TYPES = ((0, 0, 0), (1, 1, 0), (0, 0), (0, 1), (1, 1))


def env(k, d):
    return type(d)(os.environ[k]) if k in os.environ else d


def hstack(v):
    return cp.hstack(list(v))


def flt(v):
    return cp.reshape(v, (v.size,), order="C")


def chebV(t, k):
    return np.polynomial.chebyshev.chebvander(2 * t - 1, k - 1)


def sortgrid(n, j):
    x = cheb(n)
    t = np.array(list(product(range(n), repeat=3)))
    if j in (0, 1, 2, 4):
        t = t[t[:, 0] <= t[:, 1]]
    if j == 0:
        t = t[t[:, 1] <= t[:, 2]]
    return x[t], tuple(t.T)


@lru_cache(None)
def dense(n, j):
    return sortgrid(n, j)


def unique(x):
    return np.unique(x.round(11), axis=0)


class Try:
    def __init__(self, beta=0.1, d=39, p=5, k=4, axis=1, tau=0.28, nw=3):
        self.beta, self.d, self.p, self.k, self.axis, self.tau, self.nw = (
            beta,
            d,
            p,
            k,
            axis,
            tau,
            nw,
        )
        self.lo = np.array([1.0, 1.0 - beta / 4])
        self.B = np.array([2.0 - beta / 2, 2.0 - beta / 4])
        self.width = self.B - self.lo
        self.bound = 4 * d + 115
        self.st = (-1.0) ** np.arange(d + 1)
        self.z = [cp.Variable(d + 1) for i in range(2)]
        self.axial = [cp.Variable(d) for i in range(2)]
        self.H = np.zeros((d + 1, d))
        for j in range(d):
            for i in range(j + 2):
                self.H[i, j] = comb(i + 7, 7) * (8 if i <= j else -j - 1) / comb(j + 9, 9) / 256
        self.zz = [zz + self.H @ u for zz, u in zip(self.z, self.axial)]
        self.add = [cp.Variable(3 + nw) for i in range(2)]
        self.scale = np.array([0.001, 0.18, 2.0, 4.0, 5.0] + [4.0] * 15)
        a = 1 + int(axis)
        self.e = env("E", 1)
        k += self.e
        self.M = [cp.Variable((2 * k + int(j < a),) * 2, symmetric=True) for j in range(p + 1)]
        self.stack = [m[-2 * k :, -2 * k :] * self.scale[j] for j, m in enumerate(self.M)]
        self.cs = [
            hstack(
                self.M[j][0, 1 + i * k : 1 + (i + 1) * k] * (110 * np.sqrt(self.scale[j]))
                for j in range(a)
            )
            for i in range(2)
        ]
        self.G0 = sum(self.M[j][0, 0] for j in range(a)) * 110**2
        self.tabs = {
            (i, j): hstack(flt(m[i * k : (i + 1) * k, j * k : (j + 1) * k]) for m in self.stack)
            for i, j in product(range(2), repeat=2)
        }
        self.q = env("CAP", 16)
        self.eq = env("COL", 0)
        self.eig = env("EIG", 1e-8)

    def radial(self, s):
        return 2 * N * np.exp(-8 * s[:, None]) * lag(16, self.d, 16 * s)

    def ray(self, i, t):
        A = lag(16, self.d, np.abs(t))
        A[t <= 0] *= -self.st
        return A / np.max(abs(A), axis=1)[:, None]

    def weights(self, x, i):
        a = 1 + (x - self.B[i]) / self.tau
        a = np.maximum(a, 0)
        return np.array(
            [comb(self.nw, j) * a**j * (1 - a) ** (self.nw - j) for j in range(1, self.nw + 1)]
        ).T

    def rho(self, x, i):
        return np.maximum(1 - (x - self.B[i]) / self.tau, 0) ** 2

    def price(self, ix, side):
        if ix == 0:
            return 1 if side else 0

    def ang(self, x, y, t):
        v = chebV(x, self.k)
        w = chebV(y, self.k)
        return (
            angle(t, self.p)[:, :, None, None] * v[:, None, :, None] * w[:, None, None, :]
        ).reshape(len(x), -1)

    def linear(self, ix, i, eval=False):
        a = self.add[i]
        z = self.z[i]
        if eval:
            a = a.value
            z = z.value
        if ix == 2:

            def fun(t):
                R = self.ray(i, t)
                pos = t > 0
                return (
                    R @ z
                    + (R * (~pos)[:, None] * ((-1.0) ** i))
                    @ (self.z[1 - i].value if eval else self.z[1 - i])
                    if i == 0
                    else R @ z
                )

            return fun
        if ix == 1:

            def fun(t):
                s = self.B[i] + t * self.tau
                return self.radial(s) @ z - self.rho(s, i) * a[1]

            return fun

        def fun(t):
            # t[:,0] fractional radial,t[:,1] fractional axial square,t[:,2] mark count
            x, w, count = t.T
            s = self.lo[i] + x * self.width[i]
            h = self.height(i, s) * w
            l = angle(np.sqrt(np.maximum(h, 0)), self.axis)
            V = chebV(x, self.k) * (1 - x[:, None])
            base = np.c_[V, h[:, None] * V[:, : self.e]]
            D1 = np.c_[np.zeros_like(V), V[:, : self.e]]
            A = (base[:, None, :] * l[:, :, None]).reshape(len(x), -1)
            D = np.tile(
                (
                    base[:, :, None] * base[:, None, :]
                    + (h * (1 - h))[:, None, None] * D1[:, :, None] * D1[:, None, :]
                ).reshape(len(x), -1)
                * 0.5,
                (1, self.p + 1),
            )
            C = self.cs[i]
            M = self.tabs[i, i]
            if eval:
                C = C.value
                M = M.value
            return (
                self.radial(s) @ z
                + (2 * N * s * h * np.exp(-8 * s))[:, None].__mul__(lag(20, self.d - 1, 16 * s))
                @ (self.axial[i].value if eval else self.axial[i])
                + A @ C
                + D @ M
                - a[0]
                + (self.weights(s, i) * count[:, None]) @ a[3:]
                - (count * (count - 1) * 0.5) * a[2]
            )

        return fun

    def height(self, i, s):
        if self.beta <= 0:
            return np.ones_like(s)
        if i == 0:
            return np.minimum(1, s / (4 * self.beta))
        return np.minimum(1, (s - self.lo[i]) ** 2 / (s * self.beta))

    def pair(self, j, data, eval=False):

        def val(v):
            return v.value if eval else v

        def term(types, x, y, v, hx, hy):
            i, l = types[:2]
            n = i ^ l
            r = self.lo[i] + x * self.width[i]
            s = self.lo[l] + y * self.width[l]
            if j < 2:
                a = self.lo[n] + v * self.width[n]
            else:
                a = self.B[n] + v * (r + s - self.B[n])
            b = 2 * (r + s) - a
            t = (r + s - a) / (2 * np.sqrt(r * s))
            u = (1 - x) * (1 - y)
            t = -t
            X, Y = chebV(x, self.k), chebV(y, self.k)
            U, V = hx / np.sqrt(r), hy / np.sqrt(s)
            a0 = np.c_[X, (U**2)[:, None] * X[:, : self.e]]
            b0 = np.c_[Y, (V**2)[:, None] * Y[:, : self.e]]
            M = a0[:, :, None] * b0[:, None, :]
            M[:, self.k :, self.k :] = (
                (t * U * V)[:, None, None] * X[:, : self.e, None] * Y[:, None, : self.e]
            )
            w = (angle(t, self.p)[:, :, None, None] * M[:, None, :, :]).reshape(len(x), -1) @ val(
                self.tabs[i, l]
            )
            if j < 2:
                return (
                    (u * w if eval else cp.multiply(u, w))
                    + self.radial(b) @ val(self.z[n])
                    - (self.weights(a, n) * self.rho(b, n)[:, None]) @ val(self.add[n][3:])
                )
            return w + self.rho(a, n) * self.rho(b, n) / np.maximum(0.05, u) * val(self.add[n][2])

        if j >= 2:
            return term(TYPES[j], *data.T)
        a0 = data[:, :3]
        b0 = np.c_[data[:, 3:], -data[:, 3:].sum(axis=1)]
        return sum(
            term(
                TYPES[j][h:] + TYPES[j][:h],
                *np.roll(a0, -h, axis=1).T,
                *np.roll(b0, -h, axis=1)[:, :2].T,
            )
            for h in range(3)
        )

    def spectral(self, i, j, t, ev=False):
        a = lag(16, self.d, -t) * self.st
        h = -((16 * j - 1) / 256) * (-t)[:, None] * self.st[:-1] * lag(20, self.d - 1, -t)
        v = lambda z: z.value if ev else z
        den = np.maximum(np.max(abs(a), axis=1), np.max(abs(h), axis=1))
        return (-a / den[:, None]) @ (v(self.zz[0]) + (-1.0) ** i * v(self.zz[1])) + (
            -h / den[:, None]
        ) @ (v(self.axial[0]) + (-1.0) ** i * v(self.axial[1]))

    def side(self, i, t, ev=False):
        a = lag(20, self.d - 1, 16 * t)
        return (a / np.max(abs(a), axis=1)[:, None]) @ (
            self.axial[i].value if ev else self.axial[i]
        )

    def qr(self, i, t, ev=False):
        Y = self.ray(i, t)
        z = [a.value if ev else a for a in self.z]
        return Y @ (z[0] + (-1) ** i * z[1]) if t[0] <= 0 else Y @ z[i]

    def cost(self):
        return (
            cp.sum(self.z[0])
            + self.G0 / (2 * N)
            + (32767 * self.add[0][0] + 32768 * self.add[1][0]) / N
        )

    def solve(self, g):
        cons = [self.st @ (self.zz[0] + self.zz[1]) == 2.0] + [
            m >> np.eye(m.shape[0]) * self.eig for m in self.M
        ]
        if not self.eq:
            cons.extend([self.z[0] == self.z[1], self.axial[0] == self.axial[1]])
        self.cons = {}
        for i in range(2):
            a = self.add[i]
            j = np.arange(1, self.q + 1)
            cons += [
                a >= 0,
                a[1:] <= max(self.q - 1, 1) * a[2],
                j * a[1] - 0.5 * j * (j - 1) * a[2] <= a[0] - 1.0e-7,
            ]
            if self.eq or i == 0:
                for j in range(2):
                    key = ("u" if not j else "q") + str(i)
                    self.cons[key] = self.spectral(i, j, g[key]) <= -env("RE", 3.0e-7)
            self.cons["w" + str(i)] = self.side(i, g["w" + str(i)]) <= -env("RE", 3.0e-7)
            sx = g["s" + str(i)]
            scale = np.clip(
                1
                / np.sqrt(np.max(abs(self.radial(self.lo[i] + self.width[i] * sx[:, 0])), axis=1)),
                0.015,
                2.0,
            )
            for t, fn in [
                ("s", cp.multiply(scale, self.linear(0, i)(sx)) <= -env("SE", 1e-6)),
                ("l", self.linear(1, i)(g["l" + str(i)]) <= -env("RE", 3e-7)),
                ("u", self.qr(i, g["u" + str(i)]) <= -env("RE", 3e-7)),
                ("v", self.qr(i, g["v" + str(i)]) <= -env("RE", 3e-7)),
            ]:
                if t == "u":
                    continue
                self.cons[t + str(i)] = fn
        for j in range(5):
            key = "p" + str(j)
            self.cons[key] = 100 * self.pair(j, g[key]) <= -env("TE", 1e-5)
        prob = cp.Problem(cp.Minimize(self.cost()), cons + list(self.cons.values()))
        import blkcvx

        c = prob.solve(
            solver="CVXOPT",
            kktsolver=blkcvx.setup,
            verbose=bool(env("VERBOSE", 0)),
            max_iters=100,
            feastol=env("TOL", 0.01),
            abstol=1.0e-7,
            reltol=5.0e-8,
            refinement=env("REF", 1),
        )
        if self.z[0].value is None:
            raise ValueError(prob.status)
        return c * 256 / 40320

    def grid(self, n):
        g = {}
        for i in range(2):
            d = self.d
            z = self.B[i] + self.tau
            g["u" + str(i)] = -np.r_[
                np.linspace(0, np.sqrt(self.bound), d * 4) ** 2, np.geomspace(self.bound, 3800, 38)
            ]
            g["v" + str(i)] = np.r_[
                np.linspace(np.sqrt(z * 16), np.sqrt(self.bound), d * 4) ** 2,
                np.geomspace(self.bound, 3800, 38),
            ]
            g["q" + str(i)] = g["u" + str(i)].copy()
            g["w" + str(i)] = (
                np.linspace(np.sqrt(self.B[i]), np.sqrt((4 * d + 144) / 16), d * 4) ** 2
            )
            g["l" + str(i)] = np.linspace(0, 1, 60)
            tr = np.array(
                list(product(cheb(80), cheb(self.axis + 1) if self.axis else [0.0], [0.0]))
            )
            ty = np.array(
                list(
                    product(1 - self.tau / self.width[i] * cheb(16), [0.0, 1.0], [1, 4, 10, self.q])
                )
            )
            g["s" + str(i)] = np.r_[tr, ty]
        for j in range(5):
            g["p" + str(j)] = sortgrid(n, j)[0]
        return g


# numerical refinement
import ctypes
from pathlib import Path

C = ctypes.CDLL(str(Path(__file__).with_name("mark.so")))
mat = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
C.scan.argtypes = (
    [ctypes.c_int] * 5
    + [ctypes.c_double] * 2
    + [mat] * 3
    + [ctypes.c_int]
    + [mat] * 2
    + [ctypes.c_int, mat]
)
C.scan.restype = None


def scanner(m):
    X, Y, Z = [
        np.ascontiguousarray([v.value for v in group], float)
        for group in ([m.tabs[i, l] for i, l in product(range(2), repeat=2)], m.add, m.z)
    ]

    def scan(j, t, mark=False):
        out = np.empty(len(t))
        sol = np.empty((len(t), 2))
        C.scan(
            m.d,
            m.p,
            m.k,
            m.nw,
            j,
            m.beta,
            m.tau,
            X,
            Y,
            Z,
            len(t),
            np.ascontiguousarray(t, float),
            out,
            m.e,
            sol,
        )
        return out if not mark else np.c_[t, sol]

    if not hasattr(m, "scan"):
        t = np.random.default_rng(42).random((100, 3))
        for j in range(5):
            test = scan(j, t, True)
            assert max(abs(scan(j, t) - m.pair(j, test, True))) < 1.0e-9, j
    m.scan = scan


def refinepeak(f, x, cols=None, steps=17):
    x = x.copy()
    w = f(x)
    if cols is None:
        cols = range(x.shape[1])
    for it in range(steps):
        step = 0.025 * 0.665**it
        for j in cols:
            p, q = x.copy(), x.copy()
            p[:, j] = np.clip(p[:, j] - step, 0, 1)
            q[:, j] = np.clip(q[:, j] + step, 0, 1)
            l, r = f(np.r_[p, q]).reshape(2, -1)
            a = x.copy()
            a[:, j] = np.clip(
                a[:, j]
                + step * np.clip(0.5 * (l - r) / np.minimum(l + r - 2 * w, -1.0e-30), -1, 1),
                0,
                1,
            )
            for t, score in [(a, f(a)), (p, l), (q, r)]:
                k = score > w
                w[k] = score[k]
                x[k] = t[k]
    return x, w


def keep(x, w, t):
    ids = []
    used = set()
    for j in np.argsort(-w):
        if w[j] < t:
            break
        z = tuple(np.array([x[j]]).reshape(-1).round(5))
        if z in used:
            continue
        used.add(z)
        ids.append(j)
    return x[ids]


def separate(m, g):
    scanner(m)
    d = env("DENSE", 31)
    ret = {}
    err = {}

    def add(key, x, w, t):
        err[key] = max(w)
        ret[key] = keep(x, w, t)

    for j in range(5):
        f = lambda t: m.scan(j, t)
        x, ix = dense(d, j)
        w = f(x)
        a = np.full((d,) * 3, -np.inf)
        a[ix] = w
        t = np.flatnonzero(w >= ndimage.maximum_filter(a, size=3)[ix])
        t = t[np.argsort(-w[t])[:200]]
        u, v = refinepeak(f, x[t])
        if j in (0, 1, 2, 4):
            u[:, :2].sort(axis=1)
        if j == 0:
            u.sort(axis=1)
        add("p" + str(j), m.scan(j, u, True), v, -2.0e-8)
    for i in range(2):
        for typ in "vuqwl":
            if typ in "uq" and i and not m.eq:
                continue
            X = {
                "w": np.linspace(np.sqrt(m.B[i]), np.sqrt(m.bound / 16), m.d * 60) ** 2,
                "q": -(np.linspace(0, np.sqrt(m.bound), m.d * 60) ** 2),
                "u": -(np.linspace(0, np.sqrt(m.bound), m.d * 60) ** 2),
                "v": np.linspace(np.sqrt(16 * (m.B[i] + m.tau)), np.sqrt(m.bound), m.d * 60) ** 2,
                "l": np.linspace(0, 1, 1601),
            }[typ]
            fun = m.linear(1, i, True) if typ == "l" else lambda t: m.qr(i, t, True)
            if typ in "uq":
                fun = lambda t: m.spectral(i, typ == "q", t, True)
            if typ == "w":
                fun = lambda t: m.side(i, t, True)
            x, w = peaks(X, fun)
            ok = (x >= min(X)) & (x <= max(X))
            add(typ + str(i), x[ok], w[ok], -1.0e-7)
        f = m.linear(0, i, True)
        arr = np.linspace(0, 1, 500)
        A = np.linspace(0, 1, 1 if m.axis == 0 else max(2, m.axis * 4))
        xs = np.array(list(product(arr, A, [0.0])))
        xt = np.array(
            list(product(1 - (1 - arr[::3]) * m.tau / m.width[i], A, np.arange(1, m.q + 1)))
        )
        pts = []
        for a in [xs, xt]:
            b = f(a).reshape(-1, len(A), len(np.unique(a[:, 2])))
            maxp = ndimage.maximum_filter(b, size=(3, 3, 1))
            l = np.flatnonzero((b == maxp) & (b >= -1.0e-3))
            pts.append(a[l])
        x = np.vstack(pts)
        if len(x) == 0:
            u = np.vstack([xs, xt])
            x = u[[np.argmax(f(u))]]
        u, v = refinepeak(f, x, [0] + ([1] if m.axis > 1 else []), 14)
        add("s" + str(i), u, v, -2.0e-7)
    return ret, err


def run(m, name):
    g = m.grid(env("GRID", 8))
    if "INIT" in os.environ:
        f = np.load(os.environ["INIT"] + ".npz")
        g = {k: (f[k] if k in f else g[k]) for k in g}
    for j in range(5):
        key = "p" + str(j)
        if g[key].shape[1] == 3:
            t = g[key]
            u = t[:, :2]
            i, l = TYPES[j][:2]
            h = [
                np.sqrt(m.height(o, s)) * np.sqrt(s)
                for o, s in [
                    (i, m.lo[i] + u[:, 0] * m.width[i]),
                    (l, m.lo[l] + u[:, 1] * m.width[l]),
                ]
            ]
            g[key] = np.c_[t, np.zeros((len(t), 2))]
            a0 = np.where(u[:, 0] < 0.05)[0]
            if len(a0) > 60:
                a0 = a0[:60]
            v, w = h[0][a0], h[1][a0]
            parts = [g[key]]
            for x, y in [(v, -w), (v, w), (v, 0 * w), (0 * v, w)]:
                if j < 2:
                    r = m.lo[0] + t[a0, 2] * m.width[0]
                    z = np.sqrt(m.height(0, r) * r)
                    d = np.minimum(1, z / np.maximum(abs(x + y), 1.0e-8))
                else:
                    d = 1.0
                parts.append(np.c_[t[a0], x * d, y * d])
            g[key] = unique(np.vstack(parts))
    t0 = time.time()
    for it in range(env("IT", 12)):
        c = m.solve(g)
        u, err = separate(m, g)
        show = lambda v: round(v, 5) if abs(v) > 1.0e-3 else float("%.2g" % v)
        print(
            it,
            round(time.time() - t0, 2),
            sum(map(len, g.values())),
            c,
            [show(w) for w in err.values()],
            flush=True,
        )
        np.savez(
            name,
            **g,
            z=np.array([v.value for v in m.z]),
            a=np.array([v.value for v in m.add]),
            axial=np.array([v.value for v in m.axial]),
            G0=m.G0.value,
            val=c,
            beta=m.beta,
            **{"d" + k: y.dual_value for k, y in m.cons.items()},
            **{"M" + str(j): v.value for j, v in enumerate(m.M)},
        )
        if sum(map(len, u.values())) == 0:
            break
        for k in u:
            g[k] = unique(np.concatenate([g[k], u[k]]))


if __name__ == "__main__":
    b, d, p, k, name = sys.argv[1:6]
    m = Try(float(b), int(d), int(p), int(k), env("AX", 1), env("TAU", 0.28), env("NW", 3))
    run(m, name)
