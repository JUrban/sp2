"""Three physical layers, angular kernels on L and t+L, unpaired sign tests."""

from tpold import *
import warnings

warnings.filterwarnings("ignore", message="Solution may be inaccurate")
FAST = ctypes.CDLL(str(Path(__file__).with_name("tpfast.so")))
FAST.scan.argtypes = (
    [ctypes.c_int] * 3 + [ctypes.c_double] * 2 + [real] * 5 + [ctypes.c_int] * 2 + [real] * 2
)
FAST.scan.restype = None


class Stride(Model2):
    def __init__(self, beta=1, d=49, k=5, p=5, n=4, charge=True):
        super().__init__(beta, d, k, p)
        self.z.append(cp.Variable(d + 1))
        self.pts = np.linspace(-1, 1, n + 1)
        self.cut = 1 + min(beta, 1) if charge else beta
        self.blocks = 6 if charge else 5
        self.r = 2.0
        assert 0.172 <= beta <= 2
        self.top = 0
        self.longs = 0
        self.nf = n

    def objective2(self):
        return cp.sum(self.z[0]) + self.G0 / (2 * N)

    def dome(self, s, i):
        A, D = self.geom(s)
        if i:
            rows = np.ones((len(s), 2 * self.p + 1))
            rows[:, 1::2] *= s[:, None]
            D = (D[:, : self.k**2, None] * rows[:, None, :]).swapaxes(1, 2).reshape(len(s), -1)
        return self.radial(s) @ self.z[i] / (1 + i) + A @ self.aux[i] + D @ self.G[i * 2]

    def cc(self, r, s, t, raw):
        m = super().cc(r, s, t, raw).reshape(len(r), 2 * self.p + 1, -1)
        m[:, 1::2] *= np.sqrt(r * s)[:, None, None]
        return m.reshape(len(r), -1)

    def block(self, x, i):
        r, s, a = x.T
        if i == 0:
            w, k, f = self.triangles(x)
            return k @ self.G[0] + f @ self.z[0]
        if i == 1:
            w, k, f = [u + v for u, v in zip(self.Tpair(a, r, s, 1), self.Tpair(a, s, r, 1))]
            t = (r + s - a) / (2 * np.sqrt(r * s))
            return (
                k @ self.G[1]
                + f @ self.z[1]
                + self.cc(r, s, t, False) @ self.G[2]
                + self.radial(2 * (r + s) - a) @ self.z[2] * 0.5
            )
        if i in (2, 3):
            w, k = self.above(x)
            return k @ self.G[i - 2]
        if i in (4, 5):
            hi = 2 * (r + s) - (self.cut if i == 4 else self.beta)
            lo = 2 if i == 4 else 2 * (r + s) - self.cut
            q = hi + (lo - hi) * a
            t = (r + s - q) / (2 * np.sqrt(r * s))
            z = self.cc(r, s, t, True) @ self.G[2]
            if i == 5:
                z += self.radial(q) @ self.z[0]
            return z
        raise ValueError(i)

    def alt(self, z):
        x, y, w = z
        return [x + y + w, x - y + w] + [
            x + (a + b) * 0.5 * y + (2 * a * b - 1) * w for a, b in zip(self.pts, self.pts[1:])
        ]

    def solve(self, g):
        t = time.time()
        blocks, Y, U, X = g
        z = self.z
        cons = [self.sig @ sum(z) == 2] + [
            v >> float(os.getenv("EIG", "5e-8")) * np.eye(v.shape[0]) for v in self.M
        ]
        sc = np.maximum(1, np.max(abs(self.radial(Y)), axis=1)) ** -0.5
        v = X[X <= 0]
        u = X[X > 0]
        for i in range(2):
            cons.append(cp.multiply(sc, self.dome(Y, i)) <= -float(os.getenv("SE", "3e-6")))
        for i in range(3):
            cons.append(
                self.rays(u[u >= (self.beta if i == 2 else 2) * 16 - 1.0e-12]) @ z[i]
                <= -float(os.getenv("RE", "5e-7"))
            )
        A = self.rays(v)
        for t in self.alt(z):
            cons.append(A @ t <= -float(os.getenv("RE", "5e-7")))
        for i, x in enumerate(blocks):
            cons.append(self.block(x, i) * 100 <= -float(os.getenv("TE", "3e-5")))
        cost = self.objective2()
        prob = cp.Problem(cp.Minimize(cost), cons)
        import blkcvx

        sol = prob.solve(
            solver="CVXOPT",
            kktsolver=blkcvx.setup,
            verbose=bool(int(os.getenv("DEBUG", "0"))),
            max_iters=100,
            feastol=float(os.getenv("TOL", ".01")),
            abstol=1.0e-7,
            reltol=5.0e-8,
            refinement=int(os.getenv("REF", "1")),
        )
        self.duals = [c.dual_value for c in cons[-len(blocks) :]]
        return None if self.z[0].value is None else sol * 256 / 40320

    def grid2(self, m):
        x, Y, U, X = super().grid2(m)
        if self.blocks == 6:
            x = x + [x[-1].copy()]
        return (
            x,
            chain(np.r_[cheb(95) + 1]),
            U,
            chain(np.r_[X, np.linspace(16 * self.beta, 32, 55), 32]),
        )

    def points2(self, i, n):
        import strpeak

        return strpeak.separate(self, i, n, super().points2)

    def check2(self, x, i):
        G, Z = self.params
        c = i % 2
        y = np.empty(len(x))
        FAST.scan(
            self.k,
            self.p,
            self.d,
            self.beta,
            self.cut,
            G[c],
            G[2],
            Z[c],
            Z[2],
            Z[0],
            i,
            len(x),
            np.ascontiguousarray(x, dtype=float),
            y,
        )
        return y

    def separate2(self, g):
        params = tuple([np.ascontiguousarray(y.value) for y in A] for A in [self.G, self.z])
        self.params = params
        A, Z = params
        lo = -(np.linspace(0, np.sqrt(self.limit), self.d * 60) ** 2)
        lists = [[], []]
        for i in range(2):

            def f(x):
                D, E = self.geom(x)
                if i:
                    rows = np.ones((len(x), 2 * self.p + 1))
                    rows[:, 1::2] *= x[:, None]
                    E = (
                        (E[:, : self.k**2, None] * rows[:, None, :])
                        .swapaxes(1, 2)
                        .reshape(len(x), -1)
                    )
                return self.radial(x) @ Z[i] / (1 + i) + D @ self.aux[i].value + E @ A[i * 2]

            x = peak(np.linspace(1.0, 2.0, 4501), f)
            lists[0].append((x, f(x)))
        for beta, z in [(2, Z[0]), (2, Z[1]), (self.beta, Z[2])] + [(0, u) for u in self.alt(Z)]:
            hi = (
                lo[::-1]
                if not beta
                else np.linspace(np.sqrt(beta * 16), np.sqrt(self.limit), self.d * 60) ** 2
            )

            def eval2(x):
                return self.rays(x) @ z

            x = peak(hi, eval2)
            lists[1].append((x, eval2(x)))
        ret = [tuple(map(np.concatenate, zip(*s))) for s in lists]
        return [self.points2(i, int(os.getenv("DENSE", "49"))) for i in range(self.blocks)], ret


def thin(v, w, cap):
    if len(v) <= cap:
        return v
    j = np.argsort(-w)[:cap]
    return v[np.sort(j)]


def run(m, name, steps):
    start = time.time()
    x, Y, U, X = m.grid2(int(os.getenv("GRID", "6")))
    Y = chain(np.array(Y))
    if os.getenv("INIT"):
        f = np.load(os.getenv("INIT") + ".npz")
        r = int(os.getenv("SUB", "1"))
        x = [
            chain(np.vstack([v, f["x%d" % i][::r]])) if "x%d" % i in f else v
            for i, v in enumerate(x)
        ]
        Y = chain(np.r_[f["Y"][::r], Y])
        X = chain(np.r_[X, f["X"][::r]])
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
            np.round([m.sig @ v.value for v in m.z], 5),
            "f0",
            sum(m.z[0].value),
            "g0",
            m.G0.value / (2 * N),
            flush=True,
        )
        print("worst", *[np.round(v[t.argmax()], 4) for v, t in a], flush=True)
        data = dict(
            z=[v.value for v in m.z],
            aux=[v.value for v in m.aux],
            head=m.G0.value,
            Y=Y,
            U=U,
            X=X,
            val=val,
            beta=m.beta,
            cut=m.cut,
            nf=m.nf,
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
        if os.getenv("CAP") and it % 4 == 0:
            cap = int(os.getenv("CAP"))
            x = [thin(v, w, cap) for v, w in zip(x, m.duals)]
        x = [chain(np.vstack([v, u])) if len(u) else v for u, v in zip(add, x)]
        Y, X = [chain(np.r_[u, v]) for u, v in zip(ext, [Y, X])]


if __name__ == "__main__":
    beta, d, k, p, save = sys.argv[1:6]
    run(
        Stride(
            float(beta),
            int(d),
            int(k),
            int(p),
            int(os.getenv("NF", "4")),
            bool(int(os.getenv("CHARGE", "1"))),
        ),
        save,
        int(os.getenv("IT", "15")),
    )
