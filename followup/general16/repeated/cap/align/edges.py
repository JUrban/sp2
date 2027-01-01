from opt import *
import warnings

warnings.filterwarnings("ignore", category=so.OptimizeWarning)


def profiles2(w, flags=0):
    return profiles()


def make(w, grid=6, flags=0):
    # degree bins, fixed score over each bin
    rows = []
    for d, l, h, K, M in profiles2(w, flags):
        a = 1
        while a <= M:
            b = min(M, a + int((a + 100) / grid))
            rows.append((d, l, h, K, a, b))
            a = b + 1
    rows.append((0, 0, 0, 1, 1, 1))
    d, l, h, K, a, b = np.array(rows).T
    z = len(K)
    ea = np.ones(z)
    ea[-1] = 0
    m = (a + b) / 2 * ea
    i, j = np.where(np.triu((d[:, None] + d <= 15) & (4 * h[:, None] * h >= 1.0)))
    p = len(i)
    print("types", z, "edges", p, flush=True)
    F = []
    E = []
    limits = []
    labels = []

    def add(name, v, e, u):
        sc = 4320 / u if u else 1
        F.append((v + 0 * m) * sc)
        E.append((e + 0 * i) * sc)
        limits.append(u * sc)
        labels.append(name)

    C = 315 / 64
    t = 1 / (5040 + C * m)
    add("F", 2 * t - 5040 * t * t, -C * t[i] * t[j], 0.75)
    x = ea / (w * K + 2 * m)
    add("W", 2 * x - w * K * x * x, -2 * x[i] * x[j], 1 - 1 / w)
    T = 89040 / 13
    A = 17535 / 1664
    C = 56 / 117
    for q in [1.4, 1.8, 2, 2.2, 2.4, 2.6, 3]:
        r = 4320.0
        v = (2 * A * q * m + r * C) / (T + A * m)
        add("R" + str(q), 2 * r * C * v - T * v * v, A * v[i] * v[j], r * r * C)
        add(
            "D" + str(q),
            2 * r * C * v - T * v * v,
            A * (q * q - ((v[i] - q) ** 2 + (v[j] - q) ** 2) / 2 + q * (v[i] + v[j] - 2 * q)),
            r * r * C,
        )
    # projections
    v = ea / (1 + m / (2 * w * K * np.where(l > 0, l, 1.0) ** 2))
    g = np.divide(v, K * l, out=ea.copy(), where=l > 0)
    add("P", (d + v * (2 - v)) / K, -g[i] * g[j] / (2 * w), 16 * (w - 1))
    # isolated
    add("Z", 1 - ea, 0, min(4320, 240 * (256 / w + (w < 256))))
    if flags & 2:
        t = 1920 / (1680 + 45 / 32 * m)
        add("J", 2 * t - 1680 / 1920 * t * t - 1, -45 / 32 / 1920 * t[i] * t[j], 0)
    return rows, i, j, np.array(F), np.array(E), np.array(limits), labels


def solve(w, grid=6, flags=0):
    rows, i, j, V, H, r, lab = make(w, grid, flags)
    n = len(rows)
    a = np.array([v[4] for v in rows])
    b = np.array([v[5] for v in rows])
    a[-1] = b[-1] = 0
    obj = np.r_[r, np.zeros(n)]
    base = np.hstack([np.vstack([-V.T] * 2), np.vstack([np.diag(a), np.diag(b)])])
    # for any i,j choose edge prices <= H
    select = np.flatnonzero(i == j)
    bounds = [(0, None)] * len(r) + [(None, None)] * n
    for it in range(120):
        R = np.zeros((len(select), n))
        k = np.arange(len(select))
        R[k, i[select]] = -0.5
        R[k, j[select]] -= 0.5
        extra = np.hstack([-H[:, select].T, R])
        res = so.linprog(
            obj,
            np.vstack([base, extra]),
            np.r_[-np.ones(2 * n), np.zeros(len(select))],
            bounds=bounds,
            options={
                "threads": 1,
                "dual_feasibility_tolerance": 1.0e-9,
                "primal_feasibility_tolerance": 1.0e-9,
            },
        )
        if not res.success:
            print(res.message)
            return
        c = res.x[: len(r)]
        u = res.x[len(r) :]
        bad = H.T @ c + (u[i] + u[j]) / 2
        if it % 10 == 0 or bad.min() > -1.0e-8:
            print(it, "upper", res.fun, "worst", bad.min(), flush=True)
        if bad.min() > -1.0e-8:
            break
        take = np.argsort(bad)[:n]
        select = np.unique(np.r_[select, take[bad[take] < -1.0e-8]])
    v = -res.ineqlin.marginals[:n]
    y = -res.ineqlin.marginals[n : 2 * n]
    print([(a, round(x, 6)) for a, x in zip(lab, c) if x > 1.0e-9])
    for k in np.flatnonzero(v + y > 1.0e-6):
        print(
            "d %2d h %5.2f sites %9.3f k<=%d   m %.3f"
            % (
                rows[k][0],
                rows[k][2],
                v[k] + y[k],
                rows[k][3],
                (v[k] * a[k] + y[k] * b[k]) / (v[k] + y[k]),
            )
        )
    return rows, c, u, lab


if __name__ == "__main__":
    solve(*map(int, sys.argv[1:]))
