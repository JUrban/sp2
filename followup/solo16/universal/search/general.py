"""Cyclic triple inequalities for general packings. Floating-point search only."""

from partner_search import Model, cheb, peaks, N, cp, np
import time, os, json, sys, ctypes, blkcvx, warnings, gpeaks as tripeak
from pathlib import Path

warnings.filterwarnings("ignore", message="Solution may be inaccurate")
real = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
FAST = ctypes.CDLL(str(Path(__file__).with_name("global.so")))
FAST.scan.argtypes = [ctypes.c_int] * 3 + [ctypes.c_double, real] + [ctypes.c_int] * 2 + [real] * 2
FAST.scan.restype = None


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


def chain(x):
    return np.unique(x, axis=0)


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


def mesh(*v):
    return np.stack(np.meshgrid(*v), axis=-1).reshape(-1, len(v))


class General(Model):
    def __init__(self, T=1.5, d=59, k=5, p=7, h=1):
        Model.__init__(self, T - 1, min(p, 7), k, d)
        self.r = T
        self.p = p
        self.h = h
        assert 1 < T < 4 and k <= 24
        self.c0 = float(os.getenv("HEAD", "100"))
        self.M = [cp.Variable((k + (i == 0),) * 2, symmetric=True) for i in range(2 * p + 1)]
        scale = np.r_[0.005, 0.03, 0.16, 0.35, 1.3, 1.5, 2.0, 2.0, np.full(60, 3.0)]
        scale *= float(os.getenv("SCALE", "1."))
        self.G = cp.hstack([vec(m[-k:, -k:]) * scale[j] for j, m in enumerate(self.M)])
        self.G0 = self.M[0][0, 0] * self.c0**2
        self.aux = self.M[0][0, 1:] * np.sqrt(scale[0]) * self.c0

    def dom(self, x):
        r = 1 + self.T * x
        V = self.pol(r) * (1 - x[:, None]) ** self.h
        D = self.K(x, x, 2 * r) * ((1 - x[:, None]) ** (2 * self.h)) * 0.5
        R = self.radial(r) * 0.5
        return V, D, R

    def K(self, x, y, w):
        r, s = 1 + self.T * x, 1 + self.T * y
        V, U = self.pol(r), self.pol(s)
        h = np.sqrt(r * s)
        a = weights(w / (2 * h), self.p)
        a[:, 1::2] *= h[:, None]
        return (a[:, :, None, None] * V[:, None, :, None] * U[:, None, None, :]).reshape(len(x), -1)

    def block(self, q, i):
        x, y, z = q.T
        if not i:
            a, b, c = 1 - x, 1 - x * y, 1 - x * y * z
            r, s, t = 1 + self.T * a, 1 + self.T * b, 1 + self.T * c
            K = (
                self.K(a, b, r + s - t)
                + self.K(a, c, r + t - s) * z[:, None] ** self.h
                + self.K(b, c, s + t - r) * (y * z)[:, None] ** self.h
            )
        else:
            r, s = 1 + self.T * x, 1 + self.T * y
            K = self.K(x, y, z * (2 * (r + s) - self.r) - r - s)
        return K @ self.G

    def solve(self, g):
        t = time.time()
        blocks, Y, X = g
        cons = [self.sig @ self.z == 1] + [
            v >> float(os.getenv("EIG", "3e-8")) * np.eye(v.shape[0]) for v in self.M
        ]
        V, D, R = self.dom(Y)
        sc = np.maximum(1, np.max(abs(R), axis=1)) ** -0.5
        cons.append(
            cp.multiply(sc, V @ self.aux + D @ self.G + R @ self.z)
            <= -float(os.getenv("SE", "2e-6"))
        )
        cons.append(self.rays(X) @ self.z <= -float(os.getenv("RE", "1e-7")))
        for i, x in enumerate(blocks):
            cons.append(self.block(x, i) * 100 <= -float(os.getenv("TE", "2e-5")))
        prob = cp.Problem(cp.Minimize(cp.sum(self.z) + self.G0 / (2 * N)), cons)
        sol = prob.solve(
            solver="CVXOPT",
            kktsolver=blkcvx.setup,
            verbose=bool(int(os.getenv("DEBUG", "0"))),
            max_iters=100,
            feastol=float(os.getenv("TOL", ".01")),
            abstol=float(os.getenv("ABS", "1.e-7")),
            reltol=5.0e-8,
            refinement=int(os.getenv("REF", "1")),
        )
        self.duals = [c.dual_value for c in cons[-4:]]
        return None if self.z.value is None else sol * 256 / 40320

    def grid2(self, m):
        r = cheb(m)
        B = mesh(r, r, cheb(max(m, 2 * self.p + 2)))
        B = B[B[:, 0] <= B[:, 1]]
        X = self.makegrid(4, 4, 50)[2]
        return [mesh(r, r, r), B], cheb(100), X

    def check2(self, x, i):
        y = np.empty(len(x))
        FAST.scan(
            self.k,
            self.p,
            self.h,
            self.r,
            self.params,
            i,
            len(x),
            np.ascontiguousarray(x, dtype=float),
            y,
        )
        return y

    def separate2(self, g):
        self.params = np.ascontiguousarray(self.G.value)
        z = self.z.value

        def f(x):
            V, D, R = self.dom(x)
            return V @ self.aux.value + D @ self.params + R @ z

        x = peak(np.linspace(0.0, 1.0, 4501), f)

        def val(u):
            return self.rays(u) @ z

        lo = -(np.linspace(np.sqrt(self.limit), 0, self.d * 70) ** 2)
        hi = np.linspace(np.sqrt(16 * self.r), np.sqrt(self.limit), self.d * 70) ** 2
        u = np.r_[peak(lo, val), peak(hi, val)]
        n = int(os.getenv("DENSE", "35"))
        return [tripeak.separate(self, i, n) for i in range(2)], [(x, f(x)), (u, val(u))]

    def testfit(self):
        rng = np.random.default_rng(42)
        for m in self.M:
            v = rng.normal(size=m.shape)
            m.value = v + v.T
        self.params = np.ascontiguousarray(self.G.value)
        for i in range(2):
            x = rng.random((100, 3))
            a = self.block(x, i).value
            b = self.check2(x, i)
            assert np.allclose(a, b, rtol=1.0e-8, atol=1.0e-9), (i, np.max(abs(a - b)))

    def data(self):
        return dict(
            z=self.z.value,
            G=self.G.value,
            aux=self.aux.value,
            head=self.G0.value,
            T=self.r,
            p=self.p,
            h=self.h,
        )


def run(m, name, steps):
    start = time.time()
    x, Y, X = m.grid2(int(os.getenv("GRID", "6")))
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
        X = X[(X <= 0) | (X >= m.s * m.r - 1.0e-12)]
    for it in range(steps):
        g = x, Y, X
        val = m.solve(g)
        if val is None:
            return
        print("solve", it, round(time.time() - start, 1), val, list(map(len, x)), flush=True)
        a, b = m.separate2(g)
        print("max", *[float("%.3g" % t.max()) for _, t in a + b], flush=True)
        print("f0", sum(m.z.value), "g0", m.G0.value / (2 * N), flush=True)
        print("worst", *[np.round(v[t.argmax()], 4) for v, t in a], flush=True)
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
        if os.getenv("CAP") and it % 5 == 1:
            cap = int(os.getenv("CAP"))
            x = [v[np.argsort(-w)[:cap]] if len(v) > cap else v for v, w in zip(x, m.duals[2:])]
        x = [chain(np.vstack([v, u])) if len(u) else v for u, v in zip(add, x)]
        Y, X = [chain(np.r_[u, v]) for u, v in zip(ext, [Y, X])]


if __name__ == "__main__":
    T, d, k, p, h, save = sys.argv[1:7]
    m = General(float(T), int(d), int(k), int(p), int(h))
    m.testfit()
    run(m, save, int(os.getenv("IT", "30")))
