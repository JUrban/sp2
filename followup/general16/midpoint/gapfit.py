"""Search for positive matrix-valued functions on centers and unordered edge midpoints."""

from weightcap import (
    WithCap,
    tripeak,
    cp,
    np,
    N,
    time,
    os,
    ctypes,
    Path,
    real,
    vec,
    chain,
    keep,
    peak,
    cheb,
)
from even_probe import lag
import sys, soclin
import gapsep

MS = ctypes.CDLL(str(Path(__file__).with_name("gapscan.so")))
MS.scan.argtypes = (
    [ctypes.c_int] * 3
    + [
        ctypes.c_double,
        real,
        ctypes.c_int,
        real,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        real,
        real,
    ]
    + [ctypes.c_int] * 2
    + [real] * 2
)
MS.scan.restype = None


def env(k, d):
    return type(d)(os.environ[k]) if k in os.environ else d


def flip(n):
    return (-1.0) ** np.arange(n + 1)


def scaled(d, t):
    v = lag(16, d, t)
    M = np.max(abs(v), axis=1)
    return v / M[:, None], M


def pl(d, q, y):
    return 2 * N * q * np.exp(-y[:, None] / 2) * lag(16, d, y)


def make(d, a, n=4, m=32):
    hi = 4 * d + 115
    return np.r_[np.linspace(np.sqrt(a), np.sqrt(hi), n * d) ** 2, np.geomspace(hi, 3800, m)[1:]]


def nu(x):
    return np.round(np.unique(x), 13)


class Mid(WithCap):
    def __init__(self, T, d, k, p, spec, R, l, c, dB, dC):
        super().__init__(T, d, k, p, 1, spec)
        assert self.s == 16 and (1.0 < R <= (1 + T) * 0.5)
        assert 2 * dB <= d + dC and dC % 2 and d % 2
        self.R = R
        self.l = l
        self.c = c
        self.b = 8 * c / (4 + c)
        self.theta = 4 / c
        self.eta = env("ETA", 0.002 * (c / 8) ** 1.5)
        self.sb = self.eta * (self.b**2 / (4 * c)) ** 4
        self.sc = self.eta**2
        self.dB = dB
        self.dC = dC
        self.B = cp.Variable(dB + 1)
        self.C = cp.Variable(dC + 1)
        self.V = [self.z, self.B, self.C]
        self.dims = [d, dB, dC]
        self.rho = env("RHO", 3.53665)
        self.m = env("M", 3655.0)
        self.ee = env("GAP", 0.05)
        self.floor = (T - R) / (T - 1) * self.ee
        self.L = [16 * T, self.b * (4 * T - 4 * (T - 1) * self.ee - R), self.c * (4 - 2 * R)]
        self.a0 = self.sig @ self.z
        self.b0 = self.eta * self.theta**4 * (flip(dB) @ self.B)
        self.c0f = self.sc * self.theta**8 * (flip(dC) @ self.C)
        self.cost = cp.sum(self.z) + self.G0 / (2 * N) + self.rho * self.m**2 * self.c0f
        assert 0 < self.ee <= 0.5
        self.rt = env("SHIFTC", 1.0)

    def Bfunc(self, r):
        return pl(self.dB, self.sb, self.b * r)

    def Cfunc(self, r):
        return pl(self.dC, self.sc, self.c * r)

    def phi(self, r):
        return np.maximum(0, (self.R - r) / (self.R - 1.0)) ** self.l

    def psi(self, r):
        return self.phi(r) * self.T / np.maximum(self.r - r, 1.0e-10)

    def block(self, q, i):
        v = super().block(q, i)
        x, y, z = q.T
        if not i:
            r, s, d = [self.r - self.T * u for u in (x, x * y, x * y * z)]

            def elem(r, s, d, scale):
                return (self.psi(r) * self.psi(s) * scale)[:, None] * self.Cfunc(d)

            C = elem(r, s, d, 1.0) + elem(r, d, s, z) + elem(s, d, r, y * z)

            def term(r, s, d):
                return self.phi(d)[:, None] * self.Bfunc(2 * (r + s) - d)

            B = (term(r, s, d) + term(s, d, r) + term(d, r, s)) / np.maximum(self.floor, x * x * y)[
                :, None
            ]
        else:
            r, s = 1 + self.T * x, 1 + self.T * y
            hi = r + s + 2 * np.sqrt(r * s)
            d = hi - (hi - self.r) * z
            C = (self.psi(r) * self.psi(s))[:, None] * self.Cfunc(d)
            B = (self.psi(r) / np.maximum(2 * self.ee, 1 - y))[:, None] * self.Bfunc(
                2 * (s + d) - r
            ) + (self.psi(s) / np.maximum(2 * self.ee, 1 - x))[:, None] * self.Bfunc(
                2 * (r + d) - s
            )
        return v + C @ self.C + B @ self.B

    def single(self, x, ev=False):
        a = lambda v: v.value if ev else v
        V, D, R = self.dom(x)
        price = V @ a(self.aux) + D @ a(self.G) + R @ a(self.z)
        for cap in self.caps:
            price += cap.single(x) @ a(vec(cap.C))
        r = 1 + self.T * x
        v = self.phi(r)
        price += (
            (self.Bfunc(r) * v[:, None]) @ a(self.B)
            + 0.5 * N * self.sc * v**2 * a(cp.sum(self.C))
            - N * self.rho * v * (a(self.b0) + self.m * a(self.c0f))
        )
        sc = np.maximum(1, np.max(abs(R), axis=1)) ** -0.5
        return price, sc

    def mat(self, t, ev=False):
        A, a = scaled(self.d, t)
        C, c = scaled(self.dC, self.theta * t)
        b = (
            lag(16, self.dB, (0.5 + 0.5 * self.theta) * t)
            / np.sqrt(a)[:, None]
            / np.sqrt(c)[:, None]
        )
        V = [v.value if ev else v for v in self.V]
        return (
            (A * self.sig) @ V[0],
            (b * flip(self.dB)) @ V[1] * np.sqrt(self.rt),
            (C * flip(self.dC)) @ V[2] * self.rt,
        )

    def obj(self, g):
        cons = [self.a0 == 1]
        eig = env("EIG", 1.1e-8)
        for v in self.M + [cap.mat for cap in self.caps]:
            cons.append(v >> eig * np.eye(v.shape[0]))
        p, s = self.single(g["Y"])
        self.cuts = {"Y": cp.multiply(s, p) <= -env("SE", 2.5e-6)}
        re = env("RE", 1.6e-7)
        for j, d in enumerate(self.dims):
            k = "u" + str(j)
            self.cuts[k] = scaled(d, g[k])[0] @ self.V[j] <= -re * (
                1.0 if j == 0 else env("ER", 0.3)
            )
        A, B, C = self.mat(g["t"])
        A = A - re
        C = C - re * self.rt * env("ER", 0.3)
        self.cuts["t"] = cp.SOC(A + C, cp.vstack([A - C, 2 * B]), axis=0)
        for i in [0, 1]:
            k = "x" + str(i)
            x = g[k]
            guard = env("EDGE", 0.02) * np.maximum(0.0, 1 - x[:, 2] * 2.7) ** 5 if i else 0.0
            self.cuts[k] = self.block(x, i) * 100 <= -env("TE", 2.8e-5) - guard
        return cp.Problem(cp.Minimize(self.cost), cons + list(self.cuts.values()))

    def solve(self, g):
        prob = self.obj(g)
        v = bool(env("VERBOSE", 0))
        if env("ALT", 0):
            val = prob.solve(
                solver="CLARABEL",
                max_threads=1,
                verbose=v,
                max_iter=150,
                tol_gap_abs=1.0e-8,
                tol_feas=1.0e-8,
            )
        else:
            val = prob.solve(
                solver="CVXOPT",
                kktsolver=soclin.setup,
                verbose=v,
                max_iters=100,
                feastol=env("TOL", 0.01),
                abstol=env("ABS", 1.0e-7),
                reltol=5.0e-8,
                refinement=env("REF", 1),
            )
        if self.z.value is None:
            raise ValueError(prob.status)
        return val * 256 / 40320

    def params2(self):
        super().params2()
        self.E = np.r_[
            self.R,
            self.l,
            self.b,
            self.c,
            self.sb,
            self.sc,
            self.dB,
            self.dC,
            self.ee,
            self.B.value,
            self.C.value,
        ]

    def check2(self, x, i):
        y = np.empty(len(x))
        MS.scan(
            self.k,
            self.p,
            self.h,
            self.r,
            self.params,
            len(self.caps),
            self.A,
            self.d,
            self.s,
            self.eps,
            np.ascontiguousarray(self.z.value),
            self.E,
            i,
            len(x),
            np.ascontiguousarray(x, dtype=float),
            y,
        )
        return y

    def testfit(self):
        rng = np.random.default_rng(311)
        self.B.value = rng.normal(size=self.B.shape)
        self.C.value = rng.normal(size=self.C.shape)
        super().testfit()
        for i in range(2):
            x = rng.random((600, 3))
            r0 = (self.R - 1) / self.T
            if not i:
                x = 1 - x * r0
            else:
                x[:, :2] *= r0
            a = self.block(x, i).value
            b = self.check2(x, i)
            assert np.allclose(a, b, rtol=1.0e-8, atol=1.0e-9), (i, np.max(abs(a - b)))

    def data(self):
        a = super().data()
        for v in ["R", "l", "c", "eta", "m", "rho", "rt", "ee"]:
            a[v] = getattr(self, v)
        for v in ["B", "C", "b0", "c0f"]:
            a[v] = getattr(self, v).value
        for k, y in self.cuts.items():
            w = y.dual_value
            a["d" + k] = np.r_[w[0][None, :], w[1]] if k == "t" else w
        return a

    def initial(self):
        init = os.getenv("INIT")
        if init:
            f = np.load(init + ".npz")
            g = {}
            for i in range(2):
                k = "x" + str(i)
                x = f[k]
                if env("SUB", 1) > 1:
                    b = f["d" + k]
                    w = b.argsort()[::-1]
                    x = np.vstack([x[w[: env("TOP", 300)]], x[w[env("TOP", 300) :: env("SUB", 1)]]])
                g[k] = x
            g["Y"] = f["Y"]
        else:
            x, Y, _ = self.grid2(env("GRID", 7))
            g = dict(x0=x[0], x1=x[1], Y=Y)
        r0 = (self.R - 1) / self.T
        g["Y"] = np.unique(np.r_[g["Y"], r0 * cheb(23)])
        g["t"] = nu(np.r_[make(self.d, 0, 2), make(self.dC, 0, 2) / self.theta])
        for j, d in enumerate(self.dims):
            g["u" + str(j)] = make(d, self.L[j])
        if init:
            if "t" in f:
                for k in ("t", "u0", "u1", "u2"):
                    x = f[k]
                    if k != "t":
                        x = x[x >= self.L[int(k[-1])] - 1.0e-12]
                    g[k] = np.unique(np.r_[g[k], x])
            else:
                x, y = f["X"], f["dX"]
                for k, ok in (("t", x <= 0), ("u0", x >= self.L[0] - 1.0e-10)):
                    i = np.where(ok & (y > env("ACTIVE", 5.0e-3)))[0]
                    g[k] = np.unique(np.r_[g[k], abs(x[i])])
        return g

    def separate(self):
        self.params = np.ascontiguousarray(self.G.value)
        self.params2()
        D = {}

        def one(k, x, f):
            u = peak(x, f)
            D[k] = u, f(u)

        r0 = (self.R - 1) / self.T
        one(
            "Y",
            np.unique(np.r_[np.linspace(0, 1, 4001), r0 * np.linspace(0, 1, 301)]),
            lambda x: self.single(x, True)[0],
        )
        for j, d in enumerate(self.dims):

            def f(u):
                return scaled(d, u)[0] @ self.V[j].value

            t = make(d, self.L[j], 55, 90)
            one("u" + str(j), t, f)

        def spect(u):
            a, b, c = self.mat(u, True)
            return 0.5 * (np.hypot(a - c, 2 * b) - a - c)

        t = np.unique(np.r_[make(self.d, 0, 64, 100), make(self.dC, 0, 50, 90) / self.theta])
        one("t", t, spect)
        n = env("DENSE", 35)
        for i in range(2):
            x, y = tripeak.separate(self, i, n)
            if env("REFINE", 1):
                t, w = gapsep.refine(self, i, n)
                x = np.vstack([x, t])
                y = np.r_[y, w]
            D["x" + str(i)] = (x, y)
        return D


def run(m, name, steps):
    g = m.initial()
    start = time.time()
    for it in range(steps):
        val = m.solve(g)
        print(
            "solve",
            it,
            round(time.time() - start, 1),
            val,
            "rhs",
            m.rho * 256 / 40320,
            "lens",
            *[len(g[k]) for k in ("t", "x0", "x1")],
            flush=True,
        )
        D = m.separate()

        def f(t):
            return float("%.3g" % t)

        print("max", *[f(t.max()) for _, t in D.values()], flush=True)
        print(
            "norms",
            *[f(np.linalg.norm(v.value)) for v in m.V],
            "terms",
            *[f(u) for u in [sum(m.z.value), m.G0.value / (2 * N), m.b0.value, m.c0f.value]],
            flush=True,
        )
        print("worst", *[np.round(v[t.argmax()], 5) for v, t in list(D.values())[-2:]], flush=True)
        data = m.data()
        data.update(g)
        data["val"] = val
        np.savez(name, **data)
        cnt = 0
        for k, (u, v) in D.items():
            if k.startswith("x"):
                cap = env("CULL", 0)
                if cap and len(g[k]) > cap and it % 4 == 2:
                    g[k] = g[k][np.argsort(-data["d" + k])[:cap]]
                u = keep(u, v, -1.0e-8)
                cnt += len(u)
                if len(u):
                    g[k] = chain(np.vstack([g[k], u]))
            else:
                ii = v > -env("CUT", 1.0e-8)
                cnt += sum(ii)
                g[k] = np.unique(np.r_[g[k], u[ii]])
        if cnt == 0:
            return


if __name__ == "__main__":
    R, c, dB, dC, save = sys.argv[1:6]
    m = Mid(
        env("TH", 1.61),
        env("DEG", 77),
        env("K", 9),
        env("ANG", 8),
        os.getenv("SPEC", "6:3:4:1.684"),
        float(R),
        env("POW", 2),
        float(c),
        int(dB),
        int(dC),
    )
    m.testfit()
    run(m, save, env("IT", 20))
