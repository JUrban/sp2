"""Periodic Poisson with an auxiliary set of weighted doubled midpoints."""

from priced import *
from even_probe import lag
import soc

MID = ctypes.CDLL(str(Path(__file__).with_name("clipped.so")))
MID.scan.argtypes = EXT.scan.argtypes[:-4] + [real] + EXT.scan.argtypes[-4:]
MID.scan.restype = None


def env(s, v):
    return float(os.getenv(s, str(v)))


class Middle(WithCap):
    def __init__(self, T, d, k, p, spec, S, w2, d1, d2):
        super().__init__(T, d, k, p, 1, spec)
        assert 1 < S < T and self.s == 16 and d1 * 2 < d + d2 and d % 2 == d2 % 2 == 1
        self.S = S
        self.clip = env("CLIP", 0.14)
        self.power = int(os.getenv("POWER", "2"))
        self.level = int(os.getenv("LEVEL", "3"))
        self.rate = [4.0, 8 * w2 / (4 + w2), w2]
        self.sc = [N, (self.rate[1] / 4) ** 8, (self.rate[2] / 4) ** 8 / N]
        self.deg = [d, d1, d2]
        self.delta = env("DELTA", 0.056)
        self.eta = env("TARGET", 0.0223) * 40320 / 256
        self.Z = [self.z, cp.Variable(d1 + 1), cp.Variable(d2 + 1)]
        self.A0 = [((-1.0) ** np.arange(h + 1)) @ z for h, z in zip(self.deg, self.Z)]
        self.low = [
            16 * T,
            self.rate[1] * (4 + 2 * (1 - self.clip) * self.T - S),
            self.rate[2] * (4 - 2 * S),
        ]

    def ell(self, r):
        return np.maximum(0, (self.S - r) / (self.S - 1)) ** self.power

    def q(self, r):
        return self.ell(r) * (self.r - r) / self.T

    def other(self, r, i):
        t = r * self.rate[i]
        return self.sc[i] * np.exp(-0.5 * t)[:, None] * lag(16, self.deg[i], t)

    def single(self, x, values=False):
        r = 1 + self.T * x
        Q = self.q(r)
        z = self.Z if not values else [v.value for v in self.Z]
        a = self.A0 if not values else [v.value for v in self.A0]
        V, D, R = self.dom(x)
        val = (
            V @ (self.aux.value if values else self.aux)
            + D @ (self.G.value if values else self.G)
            + R @ z[0]
        )
        for cap in self.caps:
            val += cap.single(x) @ (cap.C.value.ravel() if values else vec(cap.C))
        val += (2 * Q[:, None] * self.other(r, 1)) @ z[1]
        val += 0.5 * Q**2 * self.sc[2] * (np.sum(z[2]) if values else cp.sum(z[2]))
        return val - self.eta * Q * (a[1] + self.delta * a[2])

    def inv(self, x):
        p = 1
        for i in range(self.level):
            p = 1 + p * x
        return p

    def block(self, q, i):
        base = super().block(q, i)
        x, y, z = q.T

        def ce(r, s, a):
            return 2 * self.q(a)[:, None] * self.other(2 * (r + s) - a, 1)

        def term(x, y, a):
            r, s = 1 + self.T * x, 1 + self.T * y
            E = ce(r, s, a) if not i else ce(r, a, s) + ce(s, a, r)
            V = 2 * (self.ell(r) * self.ell(s))[:, None] * self.other(a, 2)
            return E / np.maximum((1 - x) * (1 - y), self.clip)[:, None], V

        if not i:
            a, b, c = 1 - x, 1 - x * y, 1 - x * y * z
            r, s, t = 1 + self.T * a, 1 + self.T * b, 1 + self.T * c
            E, V = term(a, b, t)
            for w, (e, v) in [(z, term(a, c, s)), (y * z, term(b, c, r))]:
                E += w[:, None] * e
                V += w[:, None] * v
        else:
            r, s = 1 + self.T * x, 1 + self.T * y
            hi = r + s + 2 * np.sqrt(r * s)
            E, V = term(x, y, hi + (self.r - hi) * z)
        return base + E @ self.Z[1] + V @ self.Z[2]

    def spectral(self, v):
        b = [
            lag(16, h, v * (4 / w)) * (-1.0) ** np.arange(h + 1)
            for h, w in zip(self.deg, self.rate)
        ]
        a = [np.max(abs(u), axis=1) for u in b]
        return (
            b[0] / a[0][:, None],
            b[1] / np.sqrt(a[0])[:, None] / np.sqrt(a[2])[:, None],
            b[2] / a[2][:, None],
        )

    def realbasis(self, t, i):
        b = lag(16, self.deg[i], t)
        return b / np.max(abs(b), axis=1)[:, None]

    def solve(self, g):
        t = time.time()
        blocks, Y, X = g
        eig = env("EIG", 3.0e-8)
        cons = [self.A0[0] - self.delta**2 * self.A0[2] == 1] + [
            v >> eig * np.eye(v.shape[0]) for v in self.M
        ]
        sc = np.maximum(1, np.max(abs(self.radial(1 + self.T * Y) * 0.5), axis=1)) ** -0.5
        for cap in self.caps:
            cons.append(cap.mat >> eig * np.eye(cap.mat.shape[0]))
        v = -X[X <= 0]
        u = X[X > 0]
        ep = env("RE", 3.0e-7)
        a, b, c = [s @ w for s, w in zip(self.spectral(v), self.Z)]
        cons.append(cp.SOC(a + c - 2 * ep, cp.vstack([a - c, 2 * b]), axis=0))
        for i in range(3):
            use = u[u >= self.low[i] - 1.0e-12]
            cons.append(self.realbasis(use, i) @ self.Z[i] <= -ep)
        cons.extend([self.Z[0][-1] >= ep, self.Z[2][-1] >= ep])
        cons.append(cp.multiply(sc, self.single(Y)) <= -env("SE", 5.0e-6))
        for i, x in enumerate(blocks):
            guard = env("EDGE", 0.035) * np.maximum(0.0, 1 - x[:, 2] * 2.7) ** 5 if i else 0.0
            cons.append(self.block(x, i) * 100 <= -env("TE", 5.0e-5) - guard)
        prob = cp.Problem(cp.Minimize(cp.sum(self.z) + self.G0 / (2 * N)), cons)
        sol = prob.solve(
            solver="CVXOPT",
            kktsolver=soc.setup,
            verbose=bool(int(os.getenv("DEBUG", "0"))),
            max_iters=100,
            feastol=env("TOL", 0.01),
            abstol=env("ABS", 1.0e-7),
            reltol=5.0e-8,
            refinement=int(os.getenv("REF", "1")),
        )
        self.duals = [cons[-3].dual_value, cons[-6].dual_value] + [c.dual_value for c in cons[-2:]]
        return None if self.z.value is None else sol * 256 / 40320

    def params2(self):
        super().params2()
        D = self.deg
        R = self.rate
        S = self.sc
        self.co = np.r_[
            self.S,
            self.power,
            self.clip,
            self.level,
            D[1],
            R[1],
            S[1],
            0,
            0,
            0,
            D[2],
            R[2],
            S[2],
            0,
            self.Z[1].value,
            self.Z[2].value,
        ]

    def check2(self, x, i):
        y = np.empty(len(x))
        MID.scan(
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
            self.co,
            i,
            len(x),
            np.ascontiguousarray(x, dtype=float),
            y,
        )
        return y

    def separate2(self, g):
        self.params = np.ascontiguousarray(self.G.value)
        self.params2()

        def f(x):
            return self.single(x, True)

        x = peak(np.linspace(0.0, 1.0, 4501), f)
        v = np.unique(
            np.r_[
                np.linspace(0, np.sqrt(self.limit * max(1.0, self.rate[2] / 4.0)), self.d * 140)
                ** 2,
                np.geomspace(self.limit, 3500, 100),
            ]
        )

        def neg(v):
            a, b, c = [s @ w.value for s, w in zip(self.spectral(v), self.Z)]
            return (np.hypot(a - c, 2 * b) - a - c) * 0.5

        b = peak(v, neg)
        Y = [(-b, neg(b))]
        for i in range(3):

            def pos(t):
                return self.realbasis(t, i) @ self.Z[i].value

            u = np.unique(
                np.r_[
                    np.linspace(np.sqrt(self.low[i]), np.sqrt(self.limit), self.d * 70) ** 2,
                    np.geomspace(self.limit, 3500, 100),
                ]
            )
            r = peak(u, pos)
            Y.append((r, pos(r)))
        n = int(os.getenv("DENSE", "35"))
        return [tripeak.separate(self, i, n) for i in range(2)], [
            (x, f(x)),
            tuple(map(np.concatenate, zip(*Y))),
        ]

    def testfit(self):
        for v in self.Z[1:]:
            v.value = np.random.default_rng(42).normal(size=v.shape)
        super().testfit()

    def data(self):
        a = super().data()
        a.update(
            S=self.S,
            power=self.power,
            level=self.level,
            clip=self.clip,
            delta=self.delta,
            eta=self.eta,
            rate=self.rate,
            z1=self.Z[1].value,
            z2=self.Z[2].value,
        )
        print(
            "Fourier",
            *[float("%.5g" % v.value) for v in self.A0],
            "diag",
            self.sc[2] * np.sum(a["z2"]),
            flush=True,
        )
        return a


def trial(m, name, steps):
    start = time.time()
    x, Y, X = m.grid2(int(os.getenv("GRID", "5")))
    f = np.load(os.getenv("INIT", "fix3") + ".npz")
    r = int(os.getenv("SUB", "1"))
    x = [chain(np.vstack([v, f["x%d" % i][::r]])) for i, v in enumerate(x)]
    Y = chain(np.r_[f["Y"][::r], Y])
    X = chain(
        np.r_[
            X,
            f["X"][::r],
            m.low,
            np.linspace(min(m.low), max(m.low), 95),
            -(
                np.linspace(np.sqrt(m.limit), np.sqrt(m.limit * max(1.0, m.rate[2] / 4.0)), 160)
                ** 2
            ),
        ]
    )
    for it in range(steps):
        g = x, Y, X
        val = m.solve(g)
        if val is None:
            return
        print("solve", it, round(time.time() - start, 1), val, list(map(len, x)), flush=True)
        a, b = m.separate2(g)
        print("max", *[float("%.3g" % t.max()) for _, t in a + b], flush=True)
        print("worst", *[np.round(v[t.argmax()], 4) for v, t in a + b], flush=True)
        data = m.data()
        data.update(Y=Y, X=X, val=val, dY=m.duals[0], dX=m.duals[1])
        for i, v in enumerate(x):
            data["x%d" % i] = v
            data["dx%d" % i] = m.duals[i + 2]
        np.savez(name, **data)
        add = [keep(v, t, -1.0e-8) for v, t in a]
        ext = [v[t > -2.0e-8] for v, t in b]
        if not any(map(len, add + ext)):
            return
        x = [chain(np.vstack([v, u])) if len(u) else v for u, v in zip(add, x)]
        Y, X = [chain(np.r_[u, v]) for u, v in zip(ext, [Y, X])]


if __name__ == "__main__":
    S, w2, d1, d2, save = sys.argv[1:6]
    m = Middle(
        env("T", 1.61),
        int(env("DEG", 69)),
        int(env("K", 6)),
        int(env("ANG", 8)),
        os.getenv("CAPS", "6:3:3:1.70"),
        float(S),
        float(w2),
        int(d1),
        int(d2),
    )
    m.testfit()
    trial(m, save, int(os.getenv("IT", "20")))
