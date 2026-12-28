from four import *
from scipy.special import eval_gegenbauer as Z
from collections import defaultdict


def bounds(M=7300, N=24):
    y = np.linspace(-1, 0.50, 1501)
    j = np.arange(1, N + 1)
    P = Z(j[:, None], 7, y) / Z(j[:, None], 7, 1)
    out = []
    for p in P:
        res = linprog(
            -p,
            A_ub=-P,
            b_ub=np.ones(N),
            A_eq=np.ones((1, len(y))),
            b_eq=[M - 1],
            options=dict(threads=1),
        )
        out.append(np.sqrt((1 - res.fun) / M))
    return np.array(out)


def build(r, m, q, t, bounds, n=5, cond=1, applyt=0, cut=50.0):
    minmass, B = mat(r, m, q)
    B = B.T.tocsr()
    # permutations of oriented square (0,1) and (2,3) as opposite corners.
    # weight of each orbit normalized as (minmass *4).
    rr = np.repeat(q[:, [0, 1, 2, 3]], 2, axis=1).ravel()
    ss = q[:, [2, 3, 2, 3, 0, 1, 0, 1]].ravel()
    uu = q[:, [3, 2, 3, 2, 1, 0, 1, 0]].ravel()
    idx = np.arange(len(rr)) // 8
    alpha = (r[rr] + 4 - r[ss]) / (4 * np.sqrt(np.maximum(r[rr], 1.0)))
    assert np.abs(alpha).max() < 1.001
    sub = (r[rr] > 0) & (r[rr] < cut)
    X, Y, cols, p = rr[sub], uu[sub], idx[sub], alpha[sub]
    ratio = 0.5 * minmass[cols] / m[X]
    if cond:
        labels, rows = np.unique(np.stack((X, Y), axis=1), axis=0, return_inverse=True)
        rows = rows.ravel()
        N = len(labels)
    else:
        N = len(r)
        rows = X

    def moment(v):
        return sparse.csr_matrix((ratio * v, (rows, cols)), shape=(N, len(q)))

    def poly(k, p):
        return Z(k, 7, p) / Z(k, 7, 1)

    M = moment(1.0)
    mats = []
    for k in range(1, n + 1):
        m1 = moment(poly(k, p))
        mats.extend([m1 - bounds[k - 1] * M, -m1 - bounds[k - 1] * M])
    if applyt:
        for k in range(2, applyt + 1, 2):
            A = B.multiply(poly(k, t))
            mats.extend([A - bounds[k - 1] ** 2 * B, -A - bounds[k - 1] ** 2 * B])
    return sparse.vstack(mats, format="csr"), B


def test(r, m, q, t, A, B, b, a, pr=False, limit=100, algo="highs-ds"):
    g = np.exp(-np.pi * a * r)
    ratio = 1 - np.cos(8 * np.pi * b * t)
    N = m @ g
    C = (B.T @ (g * m / N)) * ratio
    res = linprog(
        -C,
        A_ub=A,
        b_ub=np.zeros(A.shape[0]),
        A_eq=B,
        b_eq=np.ones(len(r)),
        method=algo,
        options={"time_limit": limit, "threads": 1},
    )
    v = -res.fun if res.success else res.message
    print(
        "q", len(q), "n", len(r), "A", A.shape, "nnz", A.nnz, "b", b, "a", a, "loss", v, flush=True
    )
    if pr and res.success:
        u = res.x
        root = B.multiply((m * g / N)[:, None])
        mask = (root @ u) > 1e-6
        for bs in [0, 0.5, 1, 1.5]:
            print(bs, np.round((root @ (u * (ratio >= bs)))[mask] / (root @ u)[mask], 2))
    return res


if __name__ == "__main__":
    n = int(sys.argv[1])
    cond = int(sys.argv[2])
    ah = int(sys.argv[3])
    M = int(sys.argv[4]) if len(sys.argv) > 4 else 7300
    z = bounds(M)
    print("limits", z[:12], flush=True)
    for raw in [1, 0]:
        r, m = data(raw=raw, lim=87, merge=0.35)
        q, t = quartets(r)
        A, B = build(r, m, q, t, z, n, cond, ah, cut=44)
        print(A.shape, A.nnz, flush=True)
        test(r, m, q, t, A, B, 0.756 if raw else 0.742, 0.175 if raw else 0.1, pr=True, limit=80)
