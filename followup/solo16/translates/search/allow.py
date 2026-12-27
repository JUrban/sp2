"""Parity budgets on both sets of output classes."""

# Avoid shadowing the search module with the C++ scan library geom.so.
import importlib.util
from pathlib import Path

_spec = importlib.util.spec_from_file_location("geocore", Path(__file__).with_name("geom.py"))
_core = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_core)
globals().update((k, v) for k, v in vars(_core).items() if not k.startswith("_"))


class Allow(Three):
    def __init__(self, *args):
        super().__init__(*args)
        self.tau = float(os.getenv("TAU", ".28"))
        self.ng = int(os.getenv("NG", "2"))
        assert self.nz == 3 and 0 < self.tau < 0.875 and self.ng > 0
        self.ext = 7 + 3 * self.ng
        self.add = cp.Variable(self.ext)
        self.mcap = int(os.getenv("MC", "12"))

    def objective2(self):
        return super().objective2() + self.add[0] + self.add[1] * 65536 / N

    def grid2(self, m):
        x, y, u, v = super().grid2(m)
        return (
            x,
            chain(np.r_[y, 1 - self.tau * cheb(28)]),
            u,
            chain(np.r_[v, *[16 * (h + self.tau * cheb(45)) for h in self.thresh[:3]]]),
        )

    def rho(self, i, s):
        return (np.maximum(0.0, 1 - (s - self.thresh[i]) / self.tau)) ** 2

    def price(self, i, s):
        x = np.clip(1 + (s - self.thresh[i]) / self.tau, 0.0, 1.0)
        m = self.ng
        return np.stack([comb(m, j) * x**j * (1 - x) ** (m - j) for j in range(1, m + 1)], axis=1)

    def grp(self, i):
        return slice(7 + i * self.ng, 7 + (i + 1) * self.ng)

    def adjust(self, x, c):
        B = np.zeros((len(x), self.ext))
        if c < 4:
            i, j = [(0, 0), (1, 0), (2, 0), (1, 2)][c]
            r = x[:, 0] + self.L[i]
            s = x[:, 1] + self.L[i]
            a = x[:, 2] + self.L[j]

            def term(h, g, p, q):
                B[:, self.grp(h)] -= self.price(h, p) * self.rho(g, q)[:, None]

            if c != 2:
                term(j, [0, 2, 4, 0][c], a, 2 * (r + s) - a)
            if c != 3:
                term(i, i, s, 2 * (a + r) - s)
                term(i, i, r, 2 * (a + s) - r)
        elif c <= 7:
            i, j = cols[c - 4]
            l, h = [(0, 0), (1, 1), (0, 2), (2, 2)][c - 4]
            rs = x[:, 0] + self.L[i] + x[:, 1] + self.L[j]
            lo = self.cut - rs if c == 6 else 0.0
            hi = rs - self.thresh[l]
            t = lo + (hi - lo) * x[:, 2]
            B[:, 2 + l % 2] = (
                self.rho(l, rs - t)
                * self.rho(h, rs + t)
                / np.maximum(0.05, (1 - x[:, 0]) * (1 - x[:, 1]))
            )
        return B

    def block(self, x, c):
        v = super().block(x, c)
        if c >= 8:
            return v
        return v + self.adjust(x, c) @ self.add

    def check2(self, x, i):
        v = super().check2(x, i)
        if i >= 8:
            return v
        return v + self.adjust(x, i) @ self.add.value

    def solve(self, g):
        t = time.time()
        blocks, Y, U, X = g
        z = self.z
        a = self.add
        cons = [self.sig @ sum(z) == 2, a >= 0] + [
            v >> float(os.getenv("EIG", "5e-8")) * np.eye(v.shape[0]) for v in self.M
        ]
        v = X[X <= 0]
        u = X[X > 0]
        m = self.mcap
        J = np.arange(1, m + 1)
        for i in range(3):
            b = a[i % 2]
            h = a[2 + i % 2]
            raw = a[4 + i]
            cons.extend(
                [
                    J * raw - 0.5 * (J * (J - 1)) * h <= b - 3e-7,
                    raw <= m * h,
                    a[self.grp(i)] <= m * h,
                ]
            )
            se = float(os.getenv("SE", "3e-6"))
            B = self.single(Y, i)
            sc = np.maximum(1, np.max(abs(self.radial(self.L[i] + Y)), axis=1)) ** -0.5
            cons.append(cp.multiply(sc, B - b) <= -se)
            ok = Y >= 1 - self.tau - 1.0e-10
            price = self.price(i, Y[ok] + self.L[i]) @ a[self.grp(i)]
            C = cp.vstack([B[ok] - b + j * price - j * (j - 1) / 2 * h for j in J])
            cons.append(C <= -se)
            y = (
                u[
                    (u >= (self.thresh[i]) * 16 - 1e-10)
                    & (u <= 16 * (self.thresh[i] + self.tau) + 1e-10)
                ]
                / 16
            )
            cons.append(
                self.radial(y) @ z[i] / (1 + (i > 0)) - self.rho(i, y) * raw
                <= -float(os.getenv("RE", "5.e-7"))
            )
        for i in range(len(z)):
            cons.append(
                self.rays(u[u >= (self.thresh[i] + (self.tau if i < 3 else 0.0)) * 16 - 1.0e-12])
                @ z[i]
                <= -float(os.getenv("RE", "5e-7"))
            )
        A = self.rays(v)
        for t in self.alt(z):
            cons.append(A @ t <= -float(os.getenv("RE", "5e-7")))
        cons.extend(t[-1] >= float(os.getenv("LEAD", "2e-7")) for t in (self.alt(z) + z))
        for i, x in enumerate(blocks):
            guard = (
                float(os.getenv("EDGE", ".5")) * np.maximum(0.0, 1 - x[:, 2] * 2.7) ** 5
                if i >= 8
                else 0.0
            )
            cons.append(self.block(x, i) * 100 <= -float(os.getenv("TE", "3e-5")) - guard)
        prob = cp.Problem(cp.Minimize(self.objective2()), cons)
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

    def separate2(self, g):
        A, Z, C = self.loadparams()
        lo = -(np.linspace(0, np.sqrt(self.limit), self.d * 60) ** 2)
        lists = [[], []]
        add = self.add.value
        for i in range(3):

            def f(x):
                price = self.price(i, self.L[i] + x) @ add[self.grp(i)]
                return (
                    self.single(x, i, Z, A, C)
                    - add[i % 2]
                    + np.max(
                        [
                            j * price - (j * (j - 1) / 2) * add[2 + i % 2]
                            for j in range(self.mcap + 1)
                        ],
                        axis=0,
                    )
                )

            x = peak(np.linspace(0.0, 1.0, 4501), f)
            lists[0].append((x, f(x)))

            def h(x):
                s = x / 16
                return self.radial(s) @ Z[i] / (1 + (i > 0)) - self.rho(i, s) * add[4 + i]

            x = peak(16 * (self.thresh[i] + self.tau * np.linspace(0, 1, 1001)), h)
            lists[1].append((x, h(x)))
        for beta, z in [(b + self.tau if b > 0 else 1.0e-16, w) for b, w in zip(self.thresh, Z)] + [
            (0, u) for u in self.alt(Z)
        ]:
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
        return [tripeak.separate(self, i, int(os.getenv("DENSE", "35"))) for i in range(10)], ret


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
        print("allow", np.round(m.add.value, 6), flush=True)
        data = dict(
            tau=m.tau,
            mcap=m.mcap,
            add=m.add.value,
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
    m = Allow(
        float(beta), int(d), int(k), int(p), int(os.getenv("NF", "4")), int(os.getenv("NZ", "3"))
    )
    m.add.value = np.arange(m.ext) * 0.01
    m.testfit()
    run(m, save, int(os.getenv("IT", "16")))
