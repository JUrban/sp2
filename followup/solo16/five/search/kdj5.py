"""Exchange method for joint certificates."""

from kdj import *
from kd_pol import climb, ct, Qp
from bridge_search import Search

fj = ct.CDLL(str(Path(__file__).with_name("kdj_fast.so"))).scores
fj.argtypes = (
    [ct.c_int] * 3 + [Qp] * 3 + [ct.c_double] * 3 + [ct.c_int] * 2 + [Qp] * 2 + [ct.c_int, Qp, Qp]
)
fj.restype = None


class EvalJ:
    def __init__(self, m, v, n):
        T = m.basis
        v = np.ascontiguousarray(v)
        assert T.r <= 12 and T.J == 4
        self.arg = [
            T.r,
            n,
            int(T.exact),
            v,
            np.ascontiguousarray(T.center),
            np.ascontiguousarray(T.fr4),
            v[m.Q],
            v[m.R],
            m.T,
            m.p,
            m.w,
            v[m.nk :],
            v[m.tail0 :],
        ]

    def __call__(self, p):
        y = np.zeros(len(p))
        fj(*self.arg, len(p), np.ascontiguousarray(p, dtype=float), y)
        return y


def simplices(T):
    h = T / 2
    o = (0, 0, 0, 0)
    d = (0, 0, 0, h)
    e = (0, 0, h, h)
    f = (0, h, h, h)
    r = (0, 2 - 2 * h, h, h)
    s = (0, 1 - h / 2, 1 - h / 2, h)
    t = (0, 2 / 3, 2 / 3, 2 / 3)
    v = [
        (o, d, e, f),
        (o, d, e, r),
        (o, d, s, r),
        (o, s, r, t),
        [(1, 0, 0, 0), (1, 0, h, 0), (1, h / 2, h / 2, 0)],
        [(2, 1 - h, 0, 0), (2, 0.5, 0, 0)],
        [(3, 0, 0, 0)],
        [(4, 0, 0, 0)],
    ]
    for j, V in enumerate(v):
        x = np.array(V, dtype=float)
        if 1 <= j <= 3:
            if j > 1 and h < 2 / 3 + 1.0e-6:
                continue
            x[:, -1] *= -1
        yield x


def triangles(m, z, n, d):
    ev = EvalJ(m, z, n)
    out = np.vstack([climb(ev, V, 0, d) for V in simplices(m.T)])
    return out, ev(out)


POWER = float(os.getenv("POWER", "10."))


class Adj(Joint):
    def vt(self, t):
        v = super().vt(t)
        v[:, 1] = np.sign(t - 1.0)
        v[mask(t, 1.0) | mask(t, 0.0) | mask(t, 2.0), 1] = 0
        return v

    def pair(self, mat, mode="no"):
        v = np.copy(mat)
        v[:, 3] = abs(v[:, 3])
        A, W = super().pair(v, mode)
        t, k, c, g = mat.T
        i = mask(t, 1.0)
        A[i, self.tail0 + 1] = -g[i] * c[i]
        if mode == "cost":
            t = t * t
            W += (POWER - 2.0) * t * (t - 1) * (t - 4) / 4096
        return A, W


def sample(g, D=4):
    assert g == 5
    R = [[2.0, 0, 0.0, 0]]
    R.extend([0.0, k, 4 * (k - 2), 0.0] for k in range(2, 17))
    for c in [0.5, 2 / 3]:
        for k in range(1, (18 if c == 0.5 else 21) + 1):
            R.append([c, k, k - 1, -1.0])
    for k in range(1, 37):
        R.extend([[1.0, k, k - 1, 0.0], [1.0, k, 0.0 if k <= 16 else 5 * k / 3 - 25, 0.0]])
    S = pargrid(D)
    return np.vstack([np.array(R), S])


def start(k):
    if k <= 36:
        return 1.0
    return np.floor(4.0e5 / (np.sqrt(15 * (k - 1) / (k - 15)) - 1)) / 1.0e5


def domain():
    yield (0.0, 0.5, 1, 0, -1.0)
    for k in range(1, 16):
        yield (0.5, 1.0, k, 0, -1.0)
    for k in range(1, 141):
        a = start(k)
        yield (a, 1.5, k, 1, 1.0)
        if k > 1:
            yield (a, 1.5, k, 2, 1.0)


def charges(t, k, c, sig):
    low = ((4 + t) ** 2 * (k / 15 - 1) - (k - 1) * (t - 1) ** 2) / (
        np.where(c == 2, 2 * t - 1, 1.0)
    )
    v = np.where(c == 2, np.where(k <= 16, 0.0, low), k - 1.0)
    return np.c_[t, k, v, sig]


def pargrid(d, cut=True):
    data = np.array(
        [
            v
            for v in domain()
            if not cut
            or v[2]
            in [1, 4, 8, 12, 15, 16, 17, 20, 25, 30, 34, 36, 37, 42, 50, 60, 70, 80, 100, 115, 140]
        ]
    )
    lo, hi, k, c, s = data.T
    t = lo[:, None] + (hi - lo)[:, None] * np.linspace(0, 1, d + 1)
    return charges(t.ravel(), *[np.repeat(x, d + 1) for x in (k, c, s)])


def charge(m, z, mode):
    base = np.array(list(domain()))
    lo, hi, k, c, s = base.T

    def val(t, k, c, s):
        x = charges(t, k, c, s)
        A, W = m.pair(x, mode)
        return A @ z + W, x

    # one-dimensional local maxima per model
    N = 46
    t = lo[:, None] + (hi - lo)[:, None] * np.linspace(0.0, 1.0, N + 1)
    x = t.ravel()
    F, V = val(x, *[np.repeat(q, N + 1) for q in (k, c, s)])
    y = F.reshape(t.shape)
    i, j = np.nonzero(
        (y >= np.c_[np.full(len(y), -np.inf), y[:, :-1]])
        & (y >= np.c_[y[:, 1:], np.full(len(y), -np.inf)])
    )
    q = np.argsort(y[i, j])[-45:]
    i = i[q]
    j = j[q]
    u = t[i, j]
    a = lo[i]
    b = hi[i]
    w = (b - a) / N
    g = lambda h: val(h, k[i], c[i], s[i])[0]
    for _ in range(7):
        left = g(np.maximum(u - w, a))
        right = g(np.minimum(u + w, b))
        center = g(u)
        nx = u + w * np.clip(
            0.5 * (left - right) / np.minimum(left + right - 2 * center, -1.0e-25), -1.0, 1.0
        )
        nx = np.clip(nx, a, b)
        u = np.where(g(nx) > center, nx, u)
        w *= 0.18
    V = charges(u, k[i], c[i], s[i])
    grid = np.vstack([sample(m.g, 2)[:127], V])
    A, W = m.pair(grid, mode)
    return grid, A @ z + W


def newrho(m, z):
    x = np.linspace(m.g, 8, 121)
    fun = lambda t: m.H(t) @ z[m.nu : -1] - z[-1]
    t, _ = Search.peaks(fun, x, [])
    t = np.r_[m.g, 8.0, t].clip(m.g, 8)
    return t, fun(t)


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
        y[m.nu - m.s0 :] >= 0,
    ]
    if mode == "no":
        c.append(cp.sum(xx[m.nu : -1]) == 1.0)
    else:
        c.append(cp.sum(xx[m.nu : -1]) <= 160)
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
    return z, (obj @ z + bias).max(), n, dualX, dualY


def work(
    m,
    mode,
    save="prop.npz",
    k=5,
    D=4,
    d=22,
    limit=int(os.getenv("IT", "42")),
    guard=float(os.getenv("GUARD", "3e-7")),
):
    X = orbgrid(m.g, k)
    Y = sample(m.g, D)
    Z = np.linspace(m.g, 8, 30)
    t0 = time.time()
    for it in range(limit):
        v = opt(m, mode, X, Y, Z, guard=guard)
        if v is None:
            break
        z, val, n, dx, dy = v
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
        y, b = charge(m, z, mode)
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
            np.round(z[m.nu :], 4),
            flush=True,
        )
        print("maxima", np.round(x[np.argmax(a)], 5), np.round(y[np.argmax(b)], 5), flush=True)
        np.savez(
            save,
            z=z,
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
        if a.max() < 4.0e-10 and b.max() < 1.5e-7 and c.max() < 1.0e-7:
            break
        if it % 3 == 2:
            X = X[(dx > 2.0e-8) | (X[:, 0] >= 3)]
            Y = Y[dy > 2.0e-8]
        X = np.unique(np.vstack([X, np.round(x[a > -guard * 5.0e-4], 12)]), axis=0)
        Y = np.unique(np.vstack([Y, y[b > -guard * 5.0e-4]]), axis=0)
        Z = np.unique(np.r_[Z, t[c > -guard * 3.0e-4]])
    return z


if __name__ == "__main__":
    g, n, N, r, p, w, mode, out = sys.argv[1:9]
    m = Adj(int(n), int(N), int(r), int(p), int(w), float(g))
    work(m, mode, out, d=18 if mode == "no" else 22)
