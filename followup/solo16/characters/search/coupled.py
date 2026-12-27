"""Try the relaxed cutoff below 5 using a transfer between all three outputs."""

from kdj5 import *


class JointN(Adj):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.beta = self.g - 4
        self.n0 = self.nu
        n = int(os.getenv("XI", "4"))
        self.cuts = np.linspace(1.0, (4 - self.T) * 0.5 - 1.0e-6, n - 1)
        self.mul = np.r_[self.mul[: self.nu], np.full(n, 0.00004), self.mul[self.nu :]]
        self.nu += n
        self.nv += n
        self.rho += n

    def pair(self, mat, mode="no"):
        A, W = super().pair(mat, mode)
        t, k, c, g = mat.T
        i = self.n0
        d = (k - 1 - c) * ((t > 0.0) & (t < 2.0))
        if i < self.nu:
            A[:, i] = d * (t - 4 / 3)
        for j, u in enumerate(self.cuts):
            A[:, i + 1 + j] = d * (0.5 * (t >= 4 - u - self.T) - (t <= u) * 1.0)
        return A, W


def sampled(model, D=35, cut=False):
    T = model.T
    beta = model.beta
    low = 2 - T
    M = np.unique(
        np.r_[
            np.linspace(0, low, D // 2, endpoint=False),
            np.linspace(low, beta, D // 2),
            np.linspace(beta, T, D + 1),
            1.0,
            2 / 3,
            1 / 2,
            4 / 3,
            1.083,
            1.125,
            1.2,
            1.25,
            1.345,
            1.353,
            1.375,
            1.4,
            1.475,
        ]
    )
    extra = np.r_[model.cuts, 4 - T - model.cuts]
    M = np.unique(np.r_[M, extra - 1.0e-6, extra + 1.0e-6, 1.0 - 1.0e-6, 1.0 + 1.0e-6])
    M = M[(M >= 0) & (M <= T + 1e-8)]
    R = [[2.0, 0, 0.0, 0.0]]
    R.extend([0.0, k, 4 * (k - 2), 0.0] for k in range(2, 17))
    for t in M:
        if t < low - 1.0e-8 or t == 0:
            R.append([t, 1, 0.0, -1])
            continue
        r = (t / (4 + t)) ** 2
        u = (max(t - beta, 0) / (4 + t)) ** 2
        a = (1 / 15 - u) / (r - u)
        b = (1 - u) / (r - u)
        cap = min(
            int((1 - r) / (1 / 85 - r / 15) + 1.0e-8),
            int((1 - r) / (1 / 15 - r) + 1.0e-8) if r < 1 / 15 else 1500,
        )
        equi = cap if min(abs(t - 4 / j) for j in range(2, 40, 2)) < 1e-9 else 15
        if t < beta - 1e-9:
            cap = equi
        pool = range(1, cap + 1)
        if cut:
            pool = sorted(
                set(
                    k
                    for k in [
                        1,
                        6,
                        9,
                        12,
                        15,
                        16,
                        19,
                        21,
                        24,
                        28,
                        30,
                        31,
                        32,
                        33,
                        34,
                        35,
                        36,
                        37,
                        42,
                        45,
                        50,
                        59,
                        68,
                        80,
                        85,
                        90,
                        110,
                        120,
                        125,
                        155,
                        cap,
                    ]
                    if k <= cap
                )
            )
        vals = []
        for m in pool:
            q, d = divmod(m, equi)
            c = m - 1 - (equi * q * (q - 1) + 2 * q * d) / m
            if t < beta - 1e-9:
                cm = c
            else:
                cm = max(0.0, a * m - b)
            if cm > c + 1.0e-9:
                continue
            R.append([t, m, c, np.sign(t - 1)])
            if c > cm + 1.0e-8:
                R.append([t, m, cm, np.sign(t - 1)])
    return np.array(R)


from scipy.optimize import linprog


class CJ(JointN):
    def __init__(self, *args, d=49, **kwargs):
        super().__init__(*args, **kwargs)
        self.d = d
        self.zz = np.zeros((d + 1, self.z.shape[1]))
        self.zz[: min(len(self.z), d + 1)] = self.z[: min(len(self.z), d + 1)]
        self.d0 = self.nv - len(self.z[0]) - 1
        self.z = np.eye(d + 1)
        self.sig = (-1.0) ** np.arange(d + 1)
        self.fc = 1.0 - self.sig * (np.pi / 2) ** 8 / 16
        self.unit4 = self.H([4])[0]
        self.begin = self.z, self.fc
        self.rv = Search("defects", self.d, self.g)
        self.xray = self.rv.grid(10)
        self.t = (np.pi / 2) ** 8 * self.sig / 32000
        self.lo = np.linspace(self.g, 8.0, 81)
        self.setup()

    def setup(self):
        self.z = self.zz
        self.fc = self.begin[1] @ self.zz
        self.nv = self.nu + self.zz.shape[1] + 1
        self.rho = self.nv - 1
        self.mul = np.r_[self.mul[: self.nu], np.ones(self.zz.shape[1]), 0.001]

    def obj(self, n):
        x = super().obj(n)
        x[:, self.nu : -1] += self.unit4 @ self.zz - 1.0
        return x

    def pricing(self, c, Y, Z):
        zz = self.zz
        self.zz = self.begin[0]
        self.setup()
        nn = np.arange(self.n, self.N + 1)
        outer = (
            c[-2].dual_value @ self.obj(nn) + (1000 * c[-3].dual_value) @ self.pair(Y, "no")[0]
        )[self.nu : -1] + (1000 * c[-4].dual_value) @ self.H(Z)
        # Restrict the search to a bounded part of the frequency cone.
        xray = self.xray
        H = np.vstack([self.H(self.lo), self.unit4, -self.unit4])
        B = np.r_[np.full(len(self.lo), 0.08), 2.0, 1.0]
        m = 5.0e-6
        D = self.d

        def fringe(a):
            u = Search.peaks(lambda t: self.H(t) @ a, self.lo, [])[0]
            return u[(self.H(u) @ a) > 0.08 + 1.0e-8]

        for j in range(14):
            F = self.rv.rays(xray)[:, : D + 1]
            r = linprog(
                outer,
                A_ub=np.vstack([F, H]),
                b_ub=np.r_[np.full(len(F), -m), B],
                A_eq=self.t[None, :],
                b_eq=[1.0],
                bounds=(-4500, 4500),
                method="highs-ipm",
                options=dict(
                    primal_feasibility_tolerance=1.0e-9,
                    dual_feasibility_tolerance=1.0e-9,
                    ipm_optimality_tolerance=1.0e-10,
                ),
            )
            if not r.success:
                print("pricing", r.message, flush=True)
                self.zz = zz
                self.setup()
                return
            a = r.x
            dx, errors = self.rv.extra(np.r_[a, np.zeros(8)])
            u = fringe(a)
            if not np.any(errors > -1.0e-7) and not len(u):
                break
            xray = np.unique(np.r_[xray, dx[errors > -1.0e-7]])
            H = np.vstack([H, self.H(u)])
            B = np.r_[B, np.full(len(u), 0.08)]
        print(
            "column",
            j,
            errors.max(),
            len(u),
            r.fun,
            (outer @ zz).min(),
            self.unit4 @ a,
            max(abs(a)),
            len(xray),
            np.round((self.H([self.g, 6, 7, 8, 9, 10, 11, 12]) @ a), 7),
            flush=True,
        )
        self.zz = np.c_[zz, a] if j <= 13 else zz
        self.setup()


def maxc(k):
    q = k // 15
    d = k % 15
    return k - 1 - (15 * q * (q - 1) + 2 * q * d) / k


def root(k, beta, C):
    if k < 16:
        return beta
    h = 8 * (k - 15) + 30 * (k - 1 - C) * beta
    d = 16 * (k - 15) - 15 * (k - 1 - C) * beta**2
    return max(beta, (h + (h * h + 56 * k * d) ** 0.5) / (28 * k))


def split(g):
    beta = g - 4
    T = 2 - beta / 2
    assert 0.67 < beta < 1
    for m in range(1, 16):
        yield [0.0 if m == 1 else beta / 2, beta, m, 0, -1.0]
    p = (T / (T + 4)) ** 2
    M = int((1 - p) / (1 / 85 - p / 15) + 0.0001)
    for m in range(1, M + 1):
        q = maxc(m)
        a = root(m, beta, q)
        if a > T + 1.0e-10:
            continue
        for l, r, s in [(a, 1.0, -1.0), (max(1.0, a), T, 1.0)]:
            if r < l - 1.0e-10:
                continue
            yield [l, r, m, 0, s]
            if m == 1:
                continue
            v = (max(m - 15, 0) / (15 * (m - 1))) ** 0.5
            b = (4 * v + beta) / (1.0 - v)
            if b >= l:
                yield [l, min(b, r), m, 2, s]
            if b < r:
                yield [max(b, l), r, m, 1, s]


def disc(g):
    beta = g - 4
    T = 2 - beta / 2
    R = [[2.0, 0, 0.0, 0.0]]
    R.extend([0.0, k, 4 * (k - 2), 0.0] for k in range(2, 17))
    for j in range(2, 7):
        t = 2.0 / j
        if t < beta / 2 - 1.0e-9:
            continue
        p = (t / (4 + t)) ** 2
        cap = int((1 - p) / (1 / 15 - p) + 1.0e-7)
        for k in range(1, cap + 1):
            R.append([t, k, k - 1, np.sign(t - 1)])
            if t >= beta - 1.0e-9:
                R.append(
                    [
                        t,
                        k,
                        max(
                            0.0,
                            ((4 + t) ** 2 * (k / 15 - 1) - (k - 1) * (t - beta) ** 2)
                            / (beta * (2 * t - beta)),
                        ),
                        np.sign(t - 1),
                    ]
                )
    return np.array(R)


def reprs(t, m, c, s, beta):
    p = ((4 + t) ** 2 * (m / 15 - 1) - (m - 1) * (t - beta) ** 2) / np.where(
        c == 2, beta * (2 * t - beta), 1.0
    )
    return np.c_[t, m, np.where(c == 2, p, np.where(c == 1, 0.0, maxc(m))), s]


class Sep:
    def __init__(self, m, mode, D=44):
        self.beta = m.beta
        self.m = m
        self.mode = mode
        self.d = disc(m.g)
        l, r, k, c, s = np.array(list(split(m.g))).T
        t = l[:, None] + (r - l)[:, None] * np.linspace(0, 1, D + 1)[None, :]
        self.dims = l, r, k, c, s
        self.t = t
        self.w = (r - l) / D
        data = reprs(t.ravel(), *[np.repeat(x, D + 1) for x in (k, c, s)], self.beta)
        self.update(data)

    def update(self, data=None):
        if data is not None:
            self.data = data
        self.M, self.W = self.m.pair(self.data, self.mode)

    def peak(self, z):
        l, r, k, c, s = self.dims
        y = (self.M @ z + self.W).reshape(self.t.shape)
        i, j = np.nonzero(
            (y >= np.c_[np.full(len(y), -np.inf), y[:, :-1]])
            & (y >= np.c_[y[:, 1:], np.full(len(y), -np.inf)])
        )
        q = np.argsort(y[i, j])[-130:]
        i = i[q]
        j = j[q]
        u = self.t[i, j]
        a = l[i]
        b = r[i]
        w = self.w[i]

        def val(x):
            data = reprs(x, k[i], c[i], s[i], self.beta)
            M, W = self.m.pair(data, self.mode)
            return M @ z + W

        for _ in range(8):
            left = val(np.maximum(u - w, a))
            right = val(np.minimum(u + w, b))
            center = val(u)
            nx = u + w * np.clip(
                0.5 * (left - right) / np.minimum(left + right - 2 * center, -1.0e-25), -1.0, 1.0
            )
            nx = np.clip(nx, a, b)
            u = np.where(val(nx) > center, nx, u)
            w *= 0.18
        U = reprs(u, k[i], c[i], s[i], self.beta)
        data = np.vstack([self.d, U])
        M, W = self.m.pair(data, self.mode)
        return data, M @ z + W


def opt(m, mode, X, Y, Z, reg=1.0e-8, show=False, guard=2e-7, single=False):
    ns = [m.n] if m.n == m.N or single else [m.n, m.N]
    M = np.vstack([m.orb(X, u) for u in ns])
    P, W = m.pair(Y, mode)
    A = np.zeros((len(Z), m.nv))
    A[:, m.nu : -1] = m.H(Z)
    A[:, -1] = -1.0
    nn = np.arange(m.n, m.N + 1)
    obj = m.obj(nn)
    bias = (2160.0 - nn) / 3072 * (1 if mode == "Z" else POWER if mode == "cost" else 0)
    Xs = [cp.Variable((a, a), symmetric=True) for a in m.dims]
    y = cp.Variable(m.nv - m.s0)
    xx = cp.hstack([cp.reshape(F, (a * a,), order="C") for F, a in zip(Xs, m.dims)] + [y])
    mul = m.mul
    val = cp.Variable()
    c = [F >> reg * np.eye(a) for F, a in zip(Xs, m.dims)] + [
        y[: m.nk - m.s0] >= 0,
        y[min(m.n0 + 1, m.nu) - m.s0 :] >= 0,
    ]
    if mode == "no":
        c.extend(
            [
                (m.unit4 @ m.zz) @ xx[m.nu : -1] == 1.0,
                (m.fc + float(m.n) + 10) @ xx[m.nu : -1] + (65535.0 - m.n) * xx[-1] <= 0.0,
            ]
        )
    else:
        c.extend(
            [
                cp.sum(xx[m.nu : -1]) <= 160,
                (m.t @ m.zz) @ xx[m.nu : -1] >= float(os.getenv("G0", "21")),
            ]
        )
    c.append(sum(cp.trace(W0) for W0 in Xs) <= float(os.getenv("TR", "10.")))
    c.extend(
        [
            (A * mul * 1.0e3) @ xx <= -guard,
            (P * mul * 1.0e3) @ xx <= -guard - 1.0e3 * W,
            (obj * mul) @ xx + bias <= val,
        ]
    )
    scale = np.where(np.max(abs(M), axis=1) > 2, 3.0e2, 1.0e3)
    c.append((M * mul * scale[:, None]) @ xx <= -guard)
    prob = cp.Problem(cp.Minimize(val), c)
    try:
        prob.solve(
            solver="CLARABEL",
            verbose=show,
            tol_gap_abs=1.0e-9,
            tol_gap_rel=1.0e-9,
            tol_feas=1.0e-11,
            max_iter=500,
        )
    except cp.SolverError as e:
        print(e)
        return
    if y.value is None:
        print(prob.status)
        return
    z = xx.value * mul
    n = nn[np.argmax(obj @ z + bias)]
    dualX = np.max(c[-1].dual_value.reshape(len(ns), -1), axis=0)
    dualY = c[-3].dual_value
    return z, (obj @ z + bias).max(), n, dualX, dualY, c


def work(
    m,
    mode,
    save="prop.npz",
    k=6,
    D=4,
    d=22,
    limit=int(os.getenv("IT", "42")),
    guard=float(os.getenv("GUARD", "3e-7")),
):
    if not os.getenv("COLD"):
        m.zz = np.load("pool.npy")
        m.setup()
    X = orbgrid(m.g, k)
    Y = sampled(m, 23, True)
    whole = Sep(m, mode)
    Z = np.linspace(m.g, 8, 30)
    t0 = time.time()
    for it in range(limit):
        v = opt(m, mode, X, Y, Z, guard=guard)
        if v is None:
            return
        z, val, n, dx, dy, cn = v
        for s in [m.n, m.N]:
            ev = EvalJ(m, z, s)
            T = X[:: max(1, len(X) // 40)]
            assert np.max(abs(m.orb(T, s) @ z - ev(T))) < 1.0e-9

        def sep(d):
            u, v = zip(*(triangles(m, z, s, d) for s in set([m.n, m.N])))
            return np.vstack(u), np.concatenate(v)

        x, a = sep(d)
        if a.max() < -guard * 1.0e-4:
            x, a = sep(2 * d)
        y, b = whole.peak(z)
        t, c = newrho(m, z)
        print(
            it,
            round(time.time() - t0, 1),
            len(X),
            len(Y),
            "val",
            round(float(val), 8),
            "at",
            n,
            "target",
            round(float(val) * n * {"non": 1000, "Z": 1, "O": 100, "no": 1, "cost": 1000}[mode], 1),
            "err",
            np.array([a.max(), b.max(), c.max()]),
            "pr",
            np.round([m.t @ m.zz @ z[m.nu : -1], m.unit4 @ m.zz @ z[m.nu : -1], z[-1]], 5),
            flush=True,
        )
        print(
            "maxima",
            np.round(z[m.n0 : m.nu], 7),
            np.round(x[np.argmax(a)], 5),
            np.round(y[np.argmax(b)], 5),
            flush=True,
        )
        np.savez(
            save,
            z=z,
            zz=m.zz,
            val=val,
            X=X,
            Y=Y,
            Z=Z,
            mode=mode,
            n=m.n,
            N=m.N,
            g=m.g,
            dims=m.dims,
            p=m.p,
            w=m.w,
            exact=m.exact,
        )
        if it > 7 and a.max() < 5.0e-11 and b.max() < 2.0e-8 and c.max() < 2.0e-8:
            break
        if it >= 1 and it % 3 == 1 and it < int(os.getenv("PRICE", "13")):
            m.pricing(cn, Y, Z)
            whole.update()
        if it % 3 == 2:
            X = X[(dx > 2.0e-8) | (X[:, 0] >= 3)]
            Y = Y[dy > 2.0e-8]
        X = np.unique(np.vstack([X, np.round(x[a > -guard * 5.0e-4], 12)]), axis=0)
        Y = np.unique(np.vstack([Y, y[b > -guard * 5.0e-4]]), axis=0)
        Z = np.unique(np.r_[Z, t[c > -guard * 3.0e-4]])
    return z


if __name__ == "__main__":
    g, n, N, r, p, w, mode, out = sys.argv[1:9]
    m = CJ(
        int(n),
        int(N),
        int(r),
        int(p),
        int(w),
        float(g),
        bool(int(os.getenv("EX", "1"))),
        d=int(os.getenv("DEG", "49")),
    )
    work(m, mode, out)
