"""Numerical pilot: folded lattice SDP with axial Fourier functions."""

# Loading by path avoids ambiguity with the scan library named fold.so.
import importlib.util
from pathlib import Path

_spec = importlib.util.spec_from_file_location("foldcore", Path(__file__).with_name("fold.py"))
_fold = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_fold)
globals().update((k, v) for k, v in vars(_fold).items() if not k.startswith("_"))
from even_probe import lag
import blkcvx
from functools import lru_cache


class Axis(Fold):
    def __init__(self, beta, d, k, p, h, slices=1):
        super().__init__(beta, d, k, p)
        self.h = h
        self.nf = slices
        self.ph = [cp.Variable(self.width()) for i in range(2)]
        self.V = self.bern()

    def width(self):
        return sum(self.d + 1 - j for j in range(self.h + 1))

    def bern(self):
        # Rows give Bernstein coefficients for a functional of even zonal polynomials
        H = self.h
        t = np.linspace(0, 1, H + 1)
        L = np.array([comb(H, i) * t**i * (1 - t) ** (H - i) for i in range(H + 1)]).T
        blocks = []
        for j in range(self.nf):
            X = angle(np.sqrt((t + j) / self.nf), H)
            blocks.append(np.linalg.solve(L, X))
        return np.vstack([v[:-1] for v in blocks] + [blocks[-1][-1:]])

    def harmonics(self, x):
        return [
            lag(16 + 4 * j, self.d - j, x) * (x[:, None] / 16.0) ** j for j in range(self.h + 1)
        ]

    def basis(self, x, t):
        out = []
        for j, V in enumerate(self.harmonics(x)):
            out.append(t[:, j, None] * V)
        return np.hstack(out)

    def singlemat(self, s, c, i):
        t = c if not i or self.q == 0 else c * np.minimum(1.0, (s - 1) / (2 * np.sqrt(self.q * s)))
        return 2 * N * np.exp(-8 * s[:, None]) * self.basis(16 * s, angle(t, self.h))

    def signs(self, x, negative):
        # negative true for Fourier
        vals = self.harmonics(abs(x))
        if negative:
            vals = [v * (-1.0) ** (np.arange(v.shape[1]) + j + 1) for j, v in enumerate(vals)]
        norm = np.max(abs(vals[0]), axis=1)
        return [np.hstack([c * v for c, v in zip(row, vals)]) / norm[:, None] for row in self.V]

    def e(self):
        return self.d + 1

    def objective2(self):
        return (
            cp.sum(self.ph[0][: self.e()])
            + (32767 * self.b[0][0] + 32768 * self.b[1][0]) / N
            + self.G0 / (2 * N)
        )

    def solve(self, g):
        t = time.time()
        blocks, Y, U, X = g
        z = self.z
        f = self.ph
        d1 = self.e()
        cons = (
            [self.sig @ (f[0][:d1] + f[1][:d1]) == 2]
            + [b >= 0 for b in self.b]
            + [v >> float(os.getenv("EIG", "3e-8")) * np.eye(v.shape[0]) for v in self.M]
        )
        v = X[X <= 0]
        u = X[X >= self.r * 16 - 1.0e-10]
        u0 = np.unique(np.r_[u, 16 * U, 32.0])
        A = self.signs(u0, False)
        F = self.signs(v, True)
        re = float(os.getenv("RE", "5.e-7"))
        se = float(os.getenv("SE", "3.e-6"))
        for i, b in enumerate(self.b):
            cons.extend([cp.abs(z[i]) <= float(os.getenv("BOUND", "4.")), cp.abs(f[i]) <= 8.0])
            R = self.cv(Y[:, 0], i)
            _, D = self.geom(R)
            B = self.cone(R, Y[:, 1], i)
            fx = self.singlemat(R, Y[:, 1], i)
            S = fx @ f[i] + D @ self.G[2 * i] + B @ self.aux[i] - b[0]
            sc = np.maximum(1, np.max(abs(fx[:, :d1]), axis=1)) ** -0.5
            cons.extend(
                [
                    self.rays(u) @ z[i] <= -re,
                    cp.multiply(sc, S) <= -se,
                    self.radial(U) @ z[i] - b[1] * self.chi(U) <= -re,
                ]
            )
            for a, l in zip(A, F):
                cons.append(a @ f[i] - a[:, :d1] @ z[i] <= -re)
                cons.append(l @ (f[0] + (-1) ** i * f[1]) <= -re)
            j = np.arange(1, self.K + 1)
            mask = R >= 2 - self.tau - 1.0e-11
            s = R[mask]
            arr = self.bycount(s).reshape(-1, self.nw)
            cons.extend(
                [
                    j * b[1] - (j * (j - 1) * 0.5) * b[2] <= b[0] - re,
                    cp.hstack([S[mask] + b[0]] * len(j)) - arr @ b <= -se,
                ]
            )
        for i, x in enumerate(blocks):
            cons.append(self.block(x, i) * 100 <= -float(os.getenv("TE", "3e-5")))
        cost = self.objective2()
        prob = cp.Problem(cp.Minimize(cost), cons)
        if os.getenv("CLAR", "0") == "1":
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
        else:
            sol = prob.solve(
                solver="CVXOPT",
                kktsolver=blkcvx.setup,
                verbose=bool(int(os.getenv("DEBUG", "0"))),
                max_iters=150,
                feastol=float(os.getenv("TOL", ".01")),
                abstol=1.0e-6,
                reltol=1.0e-7,
                refinement=int(os.getenv("REF", "1")),
            )
        self.duals = [c.dual_value for c in cons[-len(blocks) :]]
        return None if self.z[0].value is None else sol * 256 / 40320 * (1 + self.q) ** 8

    def separate2(self, g):
        params = tuple([np.ascontiguousarray(y.value) for y in A] for A in [self.G, self.b, self.z])
        self.params = params
        A, B, Z = params
        ph = [p.value for p in self.ph]
        lo = -(np.linspace(0, np.sqrt(self.limit), self.d * 50) ** 2)
        hi = np.linspace(np.sqrt(self.r * 16), np.sqrt(self.limit), self.d * 50) ** 2
        lists = [[], [], []]
        for i in range(2):

            def ht(x):
                return self.rays(x) @ Z[i]

            def h(x):
                return self.radial(x) @ Z[i] - B[i][1] * self.chi(x)

            for jl, R, fn in [(1, np.linspace(2.0, self.r, 1001), h), (2, hi, ht)]:
                x = peak(R, fn)
                t = fn(x)
                lists[jl].append((x, t))
            for j in range(len(self.V)):

                def ft(x):
                    return self.signs(x, True)[j] @ (ph[0] + (-1) ** i * ph[1])

                def space(x):
                    V = self.signs(x, False)[j]
                    return V @ ph[i] - V[:, : self.e()] @ Z[i]

                for R, fn in [
                    (lo[::-1], ft),
                    (np.r_[np.linspace(32, self.r * 16, 80, endpoint=False), hi], space),
                ]:
                    x = peak(R, fn)
                    t = fn(x)
                    lists[2].append((x, t))

            def f(y):
                x = self.cv(y[:, 0], i)
                D, E = self.geom(x)
                cc = self.cone(x, y[:, 1], i)
                v = (
                    self.singlemat(x, y[:, 1], i) @ ph[i]
                    + cc @ self.aux[i].value
                    + E @ A[i * 2]
                    - B[i][0]
                )
                mask = x >= 2 - self.tau - 1e-11
                if np.any(mask):
                    v[mask] += B[i][0] - np.min(self.bycount(x[mask]) @ B[i], axis=0)
                return v

            raw = np.stack(
                np.meshgrid(
                    np.linspace(0.0, 1.0, 650), cheb(2 if max(self.h, self.aug) < 2 else 17)
                ),
                axis=-1,
            )
            val = f(raw.reshape(-1, 2)).reshape(raw.shape[:2])
            mask = val >= ndimage.maximum_filter(val, size=3)
            y = raw[mask]
            vy = val[mask]
            j = np.argsort(-vy)[:35]
            y = y[j]
            vy = vy[j]
            for k in range(18):
                for dim in range(1 if max(self.h, self.aug) < 2 else 2):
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
            ph=[v.value for v in m.ph],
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
    run(
        Axis(
            float(beta),
            int(d),
            int(k),
            int(p),
            int(os.getenv("HH", "1")),
            int(os.getenv("SLC", "1")),
        ),
        save,
        int(os.getenv("IT", "15")),
    )
