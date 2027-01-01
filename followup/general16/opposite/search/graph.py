from opp import *


def avg(
    S,
    D=12,
    cap=6999,
    diag=True,
    mu=518,
    free=False,
    dual=False,
    extra=False,
    details=False,
):
    a, b = np.nonzero(np.add.outer(S, S) <= 16 + 1e-8)
    n = len(S)
    allow = (a <= b) if diag else (a == 0)
    a, b = a[allow], b[allow]
    q = np.arange(len(a))
    if diag:
        aa = np.r_[a, b[b > a]]
        bb = np.r_[b, a[b > a]]
        qq = np.r_[q, q[b > a]]
    else:
        aa = a
        bb = b
        qq = q
    z = 1 - S[bb] / (8 - S[aa] / 2)
    I = sparse.eye(n, format="csr")
    g = [
        sparse.coo_matrix((y, (aa, qq)), shape=(n, len(q))).tocsr() for y in P(z, 15, D)
    ]
    A = []
    B = []
    for j in range(1, D + 1):
        A.append(sparse.hstack([-I, -g[j]]))
        B.append(np.zeros(n))
    if extra:
        # nonedge s>8 fixed maximum
        limits = np.maximum(0, np.floor(8 / (S[S > 8] - 8) + 1e-9) - 1)
        A.append(sparse.hstack([-sparse.diags(limits) @ I[S > 8], g[0][S > 8]]))
        B.append(np.zeros(len(limits)))
    J = sparse.csr_matrix((1, len(q)))
    for j, h in enumerate(P(1 - S / 8, 16, D)):
        A.append(sparse.hstack([h[None, :] if j == 0 else -h[None, :], J]))
        B.append([cap - 1 if j == 0 else 1])
    for m in set(
        [
            int(mu) + i
            for i in [-200, -150, -100, -50, -15, -5, -1, 0, 1, 5, 15, 50, 100]
        ]
    ):
        A.append(sparse.hstack([I[0] * 2 * m, -g[0][0]]))
        B.append([m * (m + 1)])
    wt = np.zeros(n + len(q))
    wt[0] = -1
    r = linprog(wt, sparse.vstack(A), np.hstack(B))
    if not r.success:
        print(r.message)
        return [0.0]
    v = r.x[:n]
    if details:
        y = r.x[n:]
        print("k", v[0], "n", v.sum() + 1, "trace", g[0][0] @ y / v[0], flush=True)
        for i in np.flatnonzero(v > 1.0e-5):
            print(
                "%.5g: %.3f (common %.2f)" % (S[i], v[i], (g[0][i] @ y / v[i]).item())
            )
    return v[0], v, r


if __name__ == "__main__":
    for typ, S in [
        ("BW", np.array([4.0, 6.0, 8.0, 10.0, 12.0, 16.0])),
        ("narrow", s),
        ("coarse", np.arange(4, 16.001, 0.25)),
        ("fine", np.arange(4, 16.001, 0.1)),
    ]:
        for d in [True, False]:
            t = 515
            for i in range(3):
                r = avg(
                    S,
                    diag=d,
                    mu=t,
                    extra=True,
                    details=typ in ["BW", "narrow"] and i == 2,
                )
                if i >= 1 and abs(t - r[0]) < 1e-5:
                    break
                t = r[0]
            print(typ, d, round(t, 4), flush=True)
