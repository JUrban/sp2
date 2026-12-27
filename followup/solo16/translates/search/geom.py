"""Angular and cyclic bounds on three layers of translates."""

from tpold import *
from bnew import Stride, run
import warnings, blkcvx, tripeak

warnings.filterwarnings("ignore", message="Solution may be inaccurate")
LIB3 = ctypes.CDLL(str(Path(__file__).with_name("geom.so")))
LIB3.scan.argtypes = (
    [ctypes.c_int] * 4 + [ctypes.c_double] * 2 + [real] * 2 + [ctypes.c_int] * 2 + [real] * 2
)
LIB3.scan.restype = None
cols = [(0, 0), (0, 1), (1, 1), (0, 2), (1, 2), (2, 2)]


def index(i, j):
    return (j * (j + 1)) // 2 + i


class Three(Stride):
    def __init__(self, beta=1, d=39, k=4, p=5, n=4, nz=3):
        Cyc.__init__(self, 0.29, k, p, d, 3, 1, 2)
        assert 0 < beta <= 1 and k <= 24
        self.r = 2.0
        self.beta = beta
        self.gam = float(os.getenv("GAM", "0"))
        self.L = [1.0, 1.0, beta]
        self.thresh = [1 + x for x in self.L] + [0.0, 0.0]
        self.cut = 1 + beta
        self.nz = nz
        self.z = [cp.Variable(d + 1) for i in range(nz)]
        self.pts = np.linspace(-1, 1, n + 1)
        self.nf = n
        scale = np.r_[0.001, 0.01, 0.17, 0.35, 1.3, 1.5, 2.0, 2.0, np.full(30, 2.0)]
        self.M = [
            cp.Variable((j, j), symmetric=True)
            for j in [3 * k + 1] + [2 * k if i % 2 else 3 * k for i in range(1, 2 * p + 1)]
        ]
        G = [m[(j == 0) * 1 :, (j == 0) * 1 :] * scale[j] for j, m in enumerate(self.M)]

        def gr(i, j):
            out = []
            for h, M in enumerate(G):
                u = h % 2
                if i >= u:
                    out.append(vec(M[(i - u) * k : (i + 1 - u) * k, (j - u) * k : (j + 1 - u) * k]))
            return cp.hstack(out)

        self.G = [gr(i, j) for i, j in cols]
        self.G0 = self.M[0][0, 0] * (self.center**2)
        self.aux = [
            self.M[0][0, 1 + i * k : 1 + (i + 1) * k] * np.sqrt(scale[0]) * self.center
            for i in range(3)
        ]

    def alt(self, z):
        if self.nz == 3:
            return Stride.alt(self, z)
        from numpy.polynomial import Chebyshev, Polynomial

        m = len(z) - 1
        Y = []
        for a, b in zip(self.pts, self.pts[1:]):
            X = Polynomial([a, b - a])
            W = [Chebyshev.basis(j).convert(kind=Polynomial)(X) for j in range(len(z))]
            for i in range(m):
                Y.append(
                    sum(
                        sum(
                            w.coef[h] * comb(i, h) / comb(m, h)
                            for h in range(i + 1)
                            if h <= w.degree()
                        )
                        * q
                        for w, q in zip(W, z)
                    )
                )
        return Y + [sum(z)]

    def angle3(self, i, j, r, s, w, taper=True):
        x = r - self.L[i]
        y = s - self.L[j]
        V = np.polynomial.chebyshev.chebvander(2 * x - 1, self.k - 1)
        U = np.polynomial.chebyshev.chebvander(2 * y - 1, self.k - 1)
        if taper:
            V *= 1 - x[:, None]
            U *= 1 - y[:, None]
        h = np.sqrt(r * s)
        a = weights(w / (2 * h), self.p)
        if i == 0:
            a = a[:, ::2]
        else:
            a[:, 1::2] *= h[:, None]
        return (a[:, :, None, None] * V[:, None, :, None] * U[:, None, None, :]).reshape(len(x), -1)

    def single(self, x, i, Z=None, A=None, C=None):
        s = self.L[i] + x
        if Z is None:
            Z, A, C = self.z, self.G, self.aux
        V = self.pol(x + 1.0)
        D = self.angle3(i, i, s, s, 2 * s) * 0.5
        R = self.radial(s) / (1 + (i > 0))
        return R @ Z[i] + V @ C[i] + D @ A[index(i, i)]

    def block(self, x, c):
        if c < 4:
            i = 1 if c == 3 else c
            j = 2 if c == 3 else 0
            r = x[:, 0] + self.L[i]
            s = x[:, 1] + self.L[i]
            a = x[:, 2] + self.L[j]
            u, v = sorted([i, j])

            def cross(y, z):
                return self.angle3(u, v, y if j > i else a, a if j > i else y, y + a - z)

            body = self.angle3(i, i, r, s, (r + s - a) * (-1 if c == 3 else 1))
            side = cross(r, s) + cross(s, r)
            val = (
                (body + side) @ self.G[0]
                if c == 0
                else body @ self.G[index(i, i)] + side @ self.G[index(u, v)]
            )
            h = 0 if c == 3 else 2 * i
            if h < self.nz:
                val += self.radial(2 * (r + s) - a) @ self.z[h] / (1 + (h > 0))
            if i + j < self.nz:
                val += (
                    (self.radial(2 * (a + r) - s) + self.radial(2 * (a + s) - r))
                    @ self.z[i + j]
                    / (1 + (i + j > 0))
                )
            return val
        i, j = cols[c - 4]
        r = x[:, 0] + self.L[i]
        s = x[:, 1] + self.L[j]
        t = x[:, 2]
        lo = 0.0 if i == 0 else (self.cut - r - s if c == 6 else -2 * np.sqrt(r * s))
        hi = r + s - (self.cut if c == 7 else 2.0)
        return self.angle3(i, j, r, s, lo + (hi - lo) * t, False) @ self.G[c - 4]

    def solve(self, g):
        t = time.time()
        blocks, Y, U, X = g
        z = self.z
        cons = [self.sig @ sum(z) == 2] + [
            v >> float(os.getenv("EIG", "5e-8")) * np.eye(v.shape[0]) for v in self.M
        ]
        v = X[X <= 0]
        u = X[X > 0]
        for i in range(3):
            sc = np.maximum(1, np.max(abs(self.radial(self.L[i] + Y)), axis=1)) ** -0.5
            cons.append(cp.multiply(sc, self.single(Y, i)) <= -float(os.getenv("SE", "3e-6")))
        for i in range(len(z)):
            cons.append(
                self.rays(u[u >= self.thresh[i] * 16 - 1.0e-12]) @ z[i]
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

    def grid2(self, m):
        r = cheb(m)
        W = cart(r, 2)
        P = cart(r, 3)
        B = np.vstack([np.c_[W, np.full(len(W), v)] for v in r])

        def mixed(h):
            return np.stack(np.meshgrid(r, r, cheb(h)), axis=-1).reshape(-1, 3)

        S = mixed(5)
        U = np.array([])
        X = self.makegrid(4, 4, 50)[2]
        return (
            [P, B, B, B, B, S, B, S, mixed(9), B],
            cheb(80),
            U,
            chain(
                np.r_[
                    X,
                    np.linspace(16 * self.cut, 32, 55),
                    np.linspace(1.0e-15, 16 * self.cut, 49) if self.nz > 3 else 32,
                ]
            ),
        )

    def check2(self, x, i):
        G, Z = self.params
        y = np.empty(len(x))
        LIB3.scan(
            self.k,
            self.p,
            self.d,
            self.nz,
            self.beta,
            self.gam,
            G,
            Z,
            i,
            len(x),
            np.ascontiguousarray(x, dtype=float),
            y,
        )
        return y

    def loadparams(self):
        G, Z, C = [[v.value for v in S] for S in (self.G, self.z, self.aux)]
        stack = np.zeros((6, (2 * self.p + 1) * self.k**2))
        for i, g in enumerate(G):
            stack[i, : len(g)] = g
        self.params = stack, np.ascontiguousarray(Z)
        return G, Z, C

    def separate2(self, g):
        A, Z, C = self.loadparams()
        lo = -(np.linspace(0, np.sqrt(self.limit), self.d * 60) ** 2)
        lists = [[], []]
        for i in range(3):

            def f(x):
                return self.single(x, i, Z, A, C)

            x = peak(np.linspace(0.0, 1.0, 4501), f)
            lists[0].append((x, f(x)))
        for beta, z in [(max(b, 1.0e-16), w) for b, w in zip(self.thresh, Z)] + [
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

    def testfit(self):
        rng = np.random.default_rng(42)
        for m in self.M:
            v = rng.normal(size=m.shape)
            m.value = v + v.T
        for z in self.z:
            z.value = rng.normal(size=z.shape)
        self.loadparams()
        for i in range(10):
            x = rng.random((100, 3))
            a = self.block(x, i).value
            b = self.check2(x, i)
            assert np.allclose(a, b, rtol=1.0e-8, atol=1.0e-9), (i, np.max(abs(a - b)))


if __name__ == "__main__":
    beta, d, k, p, save = sys.argv[1:6]
    m = Three(
        float(beta), int(d), int(k), int(p), int(os.getenv("NF", "4")), int(os.getenv("NZ", "3"))
    )
    m.testfit()
    run(m, save, int(os.getenv("IT", "16")))
