"""Half-lattice covering method. A displacement has squared norm 4p=beta.
Scale lengths by 1/sqrt(1-p); q=p/(1-p). The odd classes have an
axial constraint on the absolute cosine, the even ones start at 1+q."""

from tpold import *
import warnings

warnings.filterwarnings("ignore", message="Solution may be inaccurate")
FOLD = ctypes.CDLL(str(Path(__file__).with_name("fold.so")))
FOLD.scan.argtypes = (
    [ctypes.c_int] * 5 + [ctypes.c_double] * 2 + [real] * 6 + [ctypes.c_int] * 2 + [real] * 2
)
FOLD.scan.restype = None


class Fold(Model2):
    def __init__(self, beta=0, d=39, k=4, p=5, tau=0.29, tail=2):
        Cyc.__init__(self, tau, k, p, d, 3, 1, tail)
        self.beta = beta
        self.q = beta / (4 - beta)
        self.b = [cp.Variable(self.nw) for i in range(2)]
        self.z = [cp.Variable(d + 1) for i in range(2)]
        self.aug = int(os.getenv("AUG", "1"))
        self.orient = float(os.getenv("AXES", "110"))
        self.M = [
            cp.Variable((2 * k + int(j <= self.aug),) * 2, symmetric=True) for j in range(p + 1)
        ]
        scale = np.r_[0.001, 0.17, 1.3, 2.0, np.full(30, 2.0)]
        G = [m[-2 * k :, -2 * k :] * scale[j] for j, m in enumerate(self.M)]
        self.G = [cp.hstack([vec(m[:k, l * k : l * k + k]) for m in G]) for l in range(2)]
        self.G.append(cp.hstack([vec(m[-k:, -k:]) for m in G]))
        self.G0 = sum(
            m[0, 0] * (self.center if j == 0 else self.orient) ** 2
            for j, m in enumerate(self.M[: self.aug + 1])
        )
        self.aux = [
            cp.hstack(
                [
                    m[0, 1 + i * k : 1 + (i + 1) * k]
                    * np.sqrt(scale[j])
                    * (self.center if j == 0 else self.orient)
                    for j, m in enumerate(self.M[: self.aug + 1])
                ]
            )
            for i in range(2)
        ]

    def objective2(self):
        return (
            cp.sum(self.z[0])
            + (32767 * self.b[0][0] + 32768 * self.b[1][0]) / N
            + self.G0 / (2 * N)
        )

    def cv(self, t, i):
        return t + 1 + (0.0 if i else (1 - t) * self.q)

    def block(self, x, i):
        r, s, a = x.T
        r = self.cv(r, i in (1, 4))
        s = self.cv(s, i in (1, 3, 4))
        if i == 0:
            w, k, f = self.triangles(np.c_[r, s, self.cv(a, 0)])
            return w @ self.b[0] + k @ self.G[0] + f @ self.z[0]
        if i == 1:
            a = self.cv(a, 0)
            w, k, f = [u + v for u, v in zip(self.Tpair(a, r, s, 0), self.Tpair(a, s, r, 0))]
            u, j, h = self.Tpair(r, s, a, 0)
            return (
                w @ self.b[1]
                + k @ self.G[1]
                + f @ self.z[1]
                + u @ self.b[0]
                + j @ self.G[2]
                + h @ self.z[0]
            )
        w, k = self.above(np.c_[r, s, a])
        return w * self.b[i % 2][2] + k @ self.G[i - 2]

    def cone(self, s, c, i):
        # s squared length, c in [0,1] times maximum admissible projection
        q = self.q
        t = c if not i or q == 0 else c * np.minimum(1.0, (s - 1) / (2 * np.sqrt(q * s)))
        return (angle(t, self.aug)[:, : self.aug + 1, None] * self.pol(s)[:, None, :]).reshape(
            len(s), -1
        )

    def solve(self, g):
        t = time.time()
        blocks, Y, U, X = g
        z = self.z
        cons = (
            [self.sig @ (z[0] + z[1]) == 2]
            + [b >= 0 for b in self.b]
            + [v >> float(os.getenv("EIG", "3e-8")) * np.eye(v.shape[0]) for v in self.M]
        )
        v = X[X <= 0]
        u = X[X > 0]
        for i, b in enumerate(self.b):
            R = self.cv(Y[:, 0], i)
            _, D = self.geom(R)
            A = self.cone(R, Y[:, 1], i)
            fx = self.radial(R)
            S = fx @ z[i] + D @ self.G[2 * i] + A @ self.aux[i] - b[0]
            sc = np.maximum(1, np.max(abs(fx), axis=1)) ** -0.5
            cons.extend(
                [
                    self.rays(u) @ z[i] <= -1e-7,
                    self.rays(v) @ (z[0] + (-1) ** i * z[1]) <= -1.0e-7,
                    cp.multiply(sc, S) <= -1.0e-6,
                    self.radial(U) @ z[i] - b[1] * self.chi(U) <= -5.0e-7,
                ]
            )
            j = np.arange(1, self.K + 1)
            mask = R >= 2 - self.tau - 1.0e-11
            s = R[mask]
            arr = self.bycount(s).reshape(-1, self.nw)
            cons.extend(
                [
                    j * b[1] - (j * (j - 1) * 0.5) * b[2] <= b[0] - 3.0e-7,
                    cp.hstack([S[mask] + b[0]] * len(j)) - arr @ b <= -1.0e-6,
                ]
            )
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
            max_threads=1,
        )
        self.duals = [c.dual_value for c in cons[-len(blocks) :]]
        return None if self.z[0].value is None else sol * 256 / 40320 * (1 + self.q) ** 8

    def grid2(self, m):
        P, B, Y, U, X = self.grid(m)
        r = cheb(m)
        a = cart(r, 2)
        T = np.concatenate([np.c_[a, np.full(len(a), q)] for q in r])
        V = np.stack(np.meshgrid(r, r, cheb(5)), axis=-1).reshape(-1, 3)
        vecy = np.unique(np.r_[cheb(46), 1 - self.tau, 1 - self.tau / (1 - self.q)])
        Y = np.stack(np.meshgrid(vecy, cheb(max(2, 2 * self.aug))), axis=-1).reshape(-1, 2)
        return [P - 1, T, B - [1, 1, 0], V, B - [1, 1, 0]], Y, U[::2], X

    def check2(self, x, i):
        G, b, z = self.params
        c = i % 2 if i >= 2 else 0
        y = np.empty(len(x))
        FOLD.scan(
            self.k,
            self.p,
            self.d,
            self.nd,
            self.tail,
            self.tau,
            self.q,
            G[[0, 2, 0, 1, 2][i]],
            G[1],
            b[c],
            b[1],
            z[c],
            z[1],
            i,
            len(x),
            np.ascontiguousarray(x, dtype=float),
            y,
        )
        return y

    def separate2(self, g):
        params = tuple([np.ascontiguousarray(y.value) for y in A] for A in [self.G, self.b, self.z])
        self.params = params
        A, B, Z = params
        lo = -(np.linspace(0, np.sqrt(self.limit), self.d * 60) ** 2)
        hi = np.linspace(np.sqrt(self.r * 16), np.sqrt(self.limit), self.d * 60) ** 2
        lists = [[], [], []]
        for i in range(2):

            def rt(x):
                return self.rays(x) @ (Z[0] + (-1) ** i * Z[1])

            def ht(x):
                return self.rays(x) @ Z[i]

            def h(x):
                return self.radial(x) @ Z[i] - B[i][1] * self.chi(x)

            for jl, R, fn in [
                (1, np.linspace(2.0, self.r, 1001), h),
                (2, lo[::-1], rt),
                (2, hi, ht),
            ]:
                x = peak(R, fn)
                t = fn(x)
                lists[jl].append((x, t))

            def f(y):
                x = self.cv(y[:, 0], i)
                D, E = self.geom(x)
                cc = self.cone(x, y[:, 1], i)
                v = self.radial(x) @ Z[i] + cc @ self.aux[i].value + E @ A[i * 2] - B[i][0]
                mask = x >= 2 - self.tau - 1e-11
                if np.any(mask):
                    v[mask] += B[i][0] - np.min(self.bycount(x[mask]) @ B[i], axis=0)
                return v

            raw = np.stack(
                np.meshgrid(np.linspace(0.0, 1.0, 650), cheb(2 if self.aug < 2 else 25)), axis=-1
            )
            val = f(raw.reshape(-1, 2)).reshape(raw.shape[:2])
            mask = val >= ndimage.maximum_filter(val, size=3)
            y = raw[mask]
            vy = val[mask]
            j = np.argsort(-vy)[:35]
            y = y[j]
            vy = vy[j]
            for k in range(18):
                for dim in range(1 if self.aug < 2 else 2):
                    Y = np.repeat(y[None], 5, axis=0)
                    Y[:, :, dim] = np.clip(
                        Y[:, :, dim]
                        + (0.06 if dim else 0.0015) * (0.47**k) * np.linspace(-1, 1, 5)[:, None],
                        0.0,
                        1.0,
                    )
                    F = f(Y.reshape(-1, 2)).reshape(5, -1)
                    j = np.argmax(F, axis=0)
                    l = np.arange(len(y))
                    y = Y[j, l]
                    vy = F[j, l]
            lists[0].append((y, vy))
        ret = [tuple(map(np.concatenate, zip(*s))) for s in lists]
        return [self.points2(i, int(os.getenv("DENSE", "39"))) for i in range(5)], ret

    def points2(self, i, n):
        shape = (n, n, n if i in (0, 1, 4) else n // 2 + 1)
        ix = np.indices(shape).reshape(3, -1).T
        if i != 3:
            ix = ix[ix[:, 0] <= ix[:, 1]]
        if i == 0:
            ix = ix[ix[:, 1] <= ix[:, 2]]
        L = np.zeros(3)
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


def run(m, name, steps):
    start = time.time()
    x, Y, U, X = m.grid2(int(os.getenv("GRID", "6")))
    Y = chain(np.array(Y))
    if os.getenv("INIT"):
        f = np.load(os.getenv("INIT") + ".npz")
        x = [f["x%d" % i] for i in range(len(x))]
        Y, U, X = f["Y"], f["U"], f["X"]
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
    run(Fold(float(beta), int(d), int(k), int(p)), save, int(os.getenv("IT", "15")))
