"""Cyclic and projected inequalities for arbitrary packings. Numerical search."""

from general import *
import weightkink as tripeak
from check_mid import HERE, Q, dyad, number, polynomial, approx, gegen
from flint import fmpq_mat
from numpy.polynomial import chebyshev as che
from functools import lru_cache

EXT = ctypes.CDLL(str(Path(__file__).with_name("weightscan.so")))
EXT.scan.argtypes = (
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
    ]
    + [ctypes.c_int] * 2
    + [real] * 2
)
EXT.scan.restype = None


@lru_cache(None)
def sourcecaps():
    return [v["cap"] for v in json.load(open(HERE / "rerun2.json"))["caps"]]


def tofloat(a):
    return np.array([[approx(t) for t in row] for row in a.tolist()])


@lru_cache(None)
def projection(j):
    w = sourcecaps()[j]
    c = float.fromhex(w["s0_hex"])
    b = number(w["b"]["b11"])
    D = polynomial(w, True, Q(0))[2] + b
    d = w["d_bv"]
    u = np.cos(np.linspace(0, np.pi, 2 * d + 1))
    v = -1 + 0.5 * (1 + u) * (1 + c)
    dcoef = che.chebfit(u, [approx(D(dyad(float(x)))) for x in v], 2 * d)
    G = fmpq_mat([[number(y) for y in row] for row in w["G"][0]["entries"]])
    Y = gegen(16, d)
    A = fmpq_mat([[p(dyad(float(x))) for p in Y] for x in v[::2]])
    H = tofloat(A * G * A.transpose())
    l, Z = np.linalg.eigh(H)
    ii = l > float(os.getenv("ETOL", "1.e-10"))
    L = Z[:, ii] / np.sqrt(l[ii])
    val = Z[:, ii] * np.sqrt(l[ii])
    U = np.block(
        [
            [L.T @ tofloat(A), np.zeros((sum(ii), 1))],
            [np.zeros((1, d + 1)), np.array([[1.0 / np.sqrt(approx(b))]])],
        ]
    )
    V = che.chebfit(u[::2], np.c_[val, np.full(d + 1, np.sqrt(approx(b)))], d)
    return c, dcoef, V, U


class Cap:
    def __init__(self, j, m, h, ell=3, f=1.0):
        self.j = j
        self.m = m
        self.h = h
        self.ell = ell
        self.f = f
        self.c, self.dc, self.V, self.U = projection(j)
        k = self.V.shape[1]
        a = self.a = cp.Variable()
        v = self.v = cp.Variable((ell, k))
        b = self.b = cp.Variable((ell, ell), symmetric=True)
        self.mat = cp.bmat([[a * np.eye(k), v.T], [v, b]])
        sc = float(os.getenv("BSC", ".001"))
        self.rho = sc * a
        self.W = 60 * sc * v
        self.C = 3600 * sc * b

    def q(self, x):
        return (1 - x) ** self.h * np.maximum(0.0, 1 - self.f * x) ** self.m

    def vectors(self, x):
        return che.chebvander(2 * x - 1, self.ell - 1)

    def single(self, x):
        v = self.vectors(x)
        p = self.q(x)[:, None, None]
        return (p * v[:, :, None] * v[:, None, :]).reshape(len(x), -1)

    def block(self, x, y, t):
        u = (2 * t + 1 - self.c) / (1 + self.c)
        P = che.chebvander(u, len(self.dc) - 1)
        H = P[:, : len(self.V)] @ self.V
        l = P @ self.dc
        q = (np.maximum(0.0, 1 - self.f * x) * np.maximum(0.0, 1 - self.f * y)) ** self.m
        vv = self.vectors(x) + self.vectors(y)
        return l * q * (self.q(x) + self.q(y)), (
            2 * q[:, None, None] * H[:, None, :] * vv[:, :, None]
        ).reshape(len(x), -1)

    def params(self):
        return np.r_[
            self.ell,
            len(self.dc),
            self.m,
            self.f,
            self.c,
            self.rho.value,
            self.dc,
            (self.W.value @ self.V.T).ravel(),
        ]

    def data(self):
        return dict(
            j=self.j,
            m=self.m,
            ell=self.ell,
            rho=self.rho.value,
            W=self.W.value @ self.U,
            C=self.C.value,
            f=self.f,
        )


class WithCap(General):
    def __init__(self, T, d, k, p, h, spec):
        super().__init__(T, d, k, p, h)
        self.s = float(os.getenv("SIGMA", "16"))
        self.caps = []
        self.eps = float(os.getenv("EPS", ".024"))
        for c in spec.split(","):
            j, m, ell, f = (c + ":1.").split(":")[:4]
            cap = Cap(int(j), int(m), h, int(ell), float(f))
            assert 1 - 0.5 / (1 + (T - 1) / max(1.0, cap.f)) <= cap.c + 1.0e-13 and cap.m > 0
            self.caps.append(cap)

    def block(self, q, i):
        x, y, z = q.T

        def term(a, b, w):
            r, s = 1 + self.T * a, 1 + self.T * b
            t = w / (2 * np.sqrt(r * s))
            return [self.K(a, b, w)] + [v for cap in self.caps for v in cap.block(a, b, t)]

        if not i:
            a, b, c = 1 - x, 1 - x * y, 1 - x * y * z
            r, s, t = 1 + self.T * a, 1 + self.T * b, 1 + self.T * c
            V = term(a, b, r + s - t)
            for powers, arr in [
                (z**self.h, term(a, c, r + t - s)),
                ((y * z) ** self.h, term(b, c, s + t - r)),
            ]:
                for j, u in enumerate(arr):
                    V[j] += powers.reshape((-1,) + (1,) * (u.ndim - 1)) * u
        else:
            r, s = 1 + self.T * x, 1 + self.T * y
            lo = -2 * np.sqrt(r * s)
            V = term(x, y, lo + z * (r + s - self.r - lo))
        val = V[0] @ self.G
        for j, cap in enumerate(self.caps):
            val += V[2 * j + 1] * cap.rho + V[2 * j + 2] @ vec(cap.W)
        if i:
            u = r + s - 2
            d = r + s - lo - z * (r + s - self.r - lo)
            g = 2 * (1 + self.eps * 0.5 - d * 0.25) / (1 - self.eps**2 / self.r)
            v = np.maximum(1.0 - g, 0.5 - 7.0 * g / 15.0)
            for b0 in [0.25, 0.33, 0.4, 0.5, 0.75, 1.0, 2.0, 4.0]:
                v = np.maximum(
                    v, ((1 / 15 + b0**2) - g * ((1 - 2 * b0) / 15 + b0**2)) / (1 + b0) ** 2
                )
            assert 0 < self.eps <= 0.01
            D = 0.5 * d - 1.0
            v = np.maximum(v, D - 6 * self.eps**2)
            for n in range(1, 10):
                v = np.maximum(v, np.minimum(1.0 / n, 32 * (D - self.eps) - 31.0 / (n + 1)))
            assert self.r >= 1.6
            for b0 in [0.33, 0.4, 0.5, 0.6, 0.75, 1.0, 1.25, 1.5]:
                av = ((1 / 15 + b0**2) - (1 - D) * ((1 - 2 * b0) / 15 + b0**2)) / (1 + b0) ** 2
                v = np.maximum(v, av - (1.0 + (b0 >= 1.0)) * self.eps**2)
            price = np.clip(v, 0.0, 1.0) * np.maximum(0.0, 1 - (u / self.eps) ** 2)
            val += (self.radial(d) * price[:, None]) @ self.z
        return val

    def solve(self, g):
        t = time.time()
        blocks, Y, X = g
        eig = float(os.getenv("EIG", "3e-8"))
        cons = [self.sig @ self.z == 1] + [v >> eig * np.eye(v.shape[0]) for v in self.M]
        V, D, R = self.dom(Y)
        sc = np.maximum(1, np.max(abs(R), axis=1)) ** -0.5
        single = V @ self.aux + D @ self.G + R @ self.z
        for cap in self.caps:
            single += cap.single(Y) @ vec(cap.C)
            cons.append(cap.mat >> eig * np.eye(cap.mat.shape[0]))
        cons.append(cp.multiply(sc, single) <= -float(os.getenv("SE", "2e-6")))
        cons.append(self.rays(X) @ self.z <= -float(os.getenv("RE", "1e-7")))
        for i, x in enumerate(blocks):
            guard = (
                float(os.getenv("EDGE", ".015")) * np.maximum(0.0, 1 - x[:, 2] * 2.7) ** 5
                if i
                else 0.0
            )
            cons.append(self.block(x, i) * 100 <= -float(os.getenv("TE", "2e-5")) - guard)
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
        return None if self.z.value is None else sol * 256 / 40320 * (self.s / 16) ** 8

    def params2(self):
        self.A = np.concatenate([c.params() for c in self.caps])

    def check2(self, x, i):
        y = np.empty(len(x))
        EXT.scan(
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
            i,
            len(x),
            np.ascontiguousarray(x, dtype=float),
            y,
        )
        return y

    def separate2(self, g):
        self.params = np.ascontiguousarray(self.G.value)
        self.params2()
        z = self.z.value

        def f(x):
            V, D, R = self.dom(x)
            val = V @ self.aux.value + D @ self.params + R @ z
            for c in self.caps:
                val += c.single(x) @ c.C.value.ravel()
            return val

        x = peak(np.linspace(0.0, 1.0, 4501), f)

        def val(u):
            return self.rays(u) @ z

        lo = -(np.linspace(np.sqrt(self.limit), 0, self.d * 70) ** 2)
        hi = np.linspace(np.sqrt(self.s * self.r), np.sqrt(self.limit), self.d * 70) ** 2
        u = np.r_[peak(lo, val), peak(hi, val)]
        n = int(os.getenv("DENSE", "35"))
        return [tripeak.separate(self, i, n) for i in range(2)], [(x, f(x)), (u, val(u))]

    def testfit(self):
        rng = np.random.default_rng(42)
        for c in self.caps:
            c.a.value = 1.0
            c.v.value = rng.normal(size=c.v.shape)
            c.b.value = np.eye(c.ell)
        self.z.value = rng.normal(size=self.z.shape)
        self.params2()
        super().testfit()

    def data(self):
        a = super().data()
        a["integer_shares"] = 2
        a["sigma"] = self.s
        a["eps"] = self.eps
        a["count"] = len(self.caps)
        for i, c in enumerate(self.caps):
            for k, v in c.data().items():
                a["cap%d_%s" % (i, k)] = v
        print("caps", np.round([x.rho.value for x in self.caps], 8), flush=True)
        return a


if __name__ == "__main__":
    T, d, k, p, h, spec, save = sys.argv[1:8]
    m = WithCap(float(T), int(d), int(k), int(p), int(h), spec)
    m.testfit()
    run(m, save, int(os.getenv("IT", "30")))
