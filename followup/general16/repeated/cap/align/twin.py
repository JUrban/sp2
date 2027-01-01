from edges import *
from functools import lru_cache


@lru_cache(None)
def function(d, x, half):
    # numerical best intercept, t=1/2 is allowed or assigned a cost
    if d <= 1:
        return max(d + 1, 1), 0
    if x >= 3:
        return 2, 0
    t = np.array([-3, -2, -1, 0, 1, 2, 0.5])
    t = t[t >= 2 * x - 4 - 1.0e-8]
    if not len(t):
        return 1, 0
    if not half and t[-1] == 0.5:
        t = t[:-1]
    y = (t - x) / (4 - x)
    q = (0.5 - x) / (4 - x)
    poly = [np.ones(len(t) + 1), np.r_[y, q]]
    for j in range(1, 13):
        poly.append(((2 * j + d - 2) * poly[1] * poly[-1] - j * poly[-2]) / (j + d - 2))
    Z = np.array(poly).T
    k = len(poly)
    r = so.linprog(np.ones(k - 1), Z[:-1, 1:], -np.ones(len(t)), options={"threads": 1})
    if not r.success:
        return 4000, 0
    return 1 + r.fun, max(0, 1 + Z[-1, 1:] @ r.x)


def input1(rows, tight=0):
    # enforce b <= P + lambda * mean triangle multiplicity
    pi = []
    for d, l, h, K, a, b in rows[:-1]:
        T = [function(15 - d, 0.25 / u, False) for u in np.linspace(l, h, 6)]
        pi.append(np.max(T, axis=0))
    return np.array(pi + [[1.0, 0.0]]).T


def input2(rows, i, j, tight=0):
    d, l, h, K, a, b = np.array(rows).T
    if tight == 0:
        u = [function(16 - k, 0, True)[0] for k in range(16)]
        return np.array(u)[np.rint(d[i] + d[j]).astype(int)]
    f = (d[i] + d[j]).astype(int)
    # sampled upper bound on the pair intersection
    c = np.minimum(h[i], h[j])
    U = np.zeros(16)
    for k in range(16):
        U[k] = max(function(15 - k, 0.25 / x, True)[0] for x in np.linspace(0.10, 4, 50))
    if tight == 1:
        return U[f]
    return np.array(
        [
            max(
                function(15 - int(k), 0.25 / x, True)[0]
                for x in np.linspace(0.10, max(0.10, y), 12)
            )
            for k, y in zip(f, c)
        ]
    )


def run(w, grid=2, flags=0, tight=0):
    rows, i, j, F, H, r, lab = make(w, grid, flags)
    n = len(rows)
    a = np.array([v[4] for v in rows])
    b = np.array([v[5] for v in rows])
    a[-1] = b[-1] = 0
    U = input2(rows, i, j, tight)
    P, G = input1(rows, tight)
    print("ranges", np.max(U), np.max(G), flush=True)
    obj = np.r_[r, np.zeros(n + n)]
    m = np.maximum(1, (a + b) / 2)
    beta = G / m
    L = np.diag(m)
    base = sparse.vstack(
        [
            sparse.hstack(
                [sparse.csr_matrix(-F.T), sparse.diags(t), sparse.diags(m - (2 - P / m) * t)]
            )
            for t in (a, b)
        ]
    )
    select = np.flatnonzero(i == j)
    bounds = [(0, None)] * len(r) + [(None, None)] * n + [(0, None)] * n
    for it in range(100):
        L = i[select]
        R = j[select]
        s = len(select)
        k = np.arange(s)
        E = sparse.csr_matrix(
            (
                np.r_[-0.5 * np.ones(2 * s), 0.5 * U[select] * beta[L], 0.5 * U[select] * beta[R]],
                (np.tile(k, 4), np.r_[L, R, L + n, R + n]),
            ),
            shape=(s, n + n),
        )
        extra = sparse.hstack([sparse.csr_matrix(-H[:, select].T), E])
        res = so.linprog(
            obj,
            sparse.vstack([base, extra]),
            np.r_[-np.ones(2 * n), np.zeros(len(select))],
            bounds=bounds,
            options={
                "threads": 1,
                "dual_feasibility_tolerance": 1.0e-8,
                "primal_feasibility_tolerance": 1.0e-8,
            },
        )
        if not res.success:
            print(res.message)
            return
        c = res.x[: len(r)]
        u = res.x[len(r) : len(r) + n]
        h = res.x[-n:] * beta
        bad = H.T @ c + (u[i] + u[j] - U * (h[i] + h[j])) / 2
        if it % 10 == 0 or bad.min() > -3.0e-8:
            print(it, "upper", res.fun, "worst", bad.min(), flush=True)
        if bad.min() > -3.0e-8:
            break
        take = np.argsort(bad)[:n]
        select = np.unique(np.r_[select, take[bad[take] < -3.0e-8]])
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
    run(*map(int, sys.argv[1:]))
