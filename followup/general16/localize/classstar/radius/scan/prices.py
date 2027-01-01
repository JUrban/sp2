from scan import *
from model import relation, entries
from scipy.spatial import ConvexHull


def caps(a):
    rows = np.where((i == a) & (b == 0))[0]
    M = np.zeros((len(rows), 3, R))
    E = []
    res = []
    L = []
    for j, g in enumerate(rows):
        r = p[g]
        T = [
            start[1] + idx[r],
            start[2] + np.where(P @ A[r] == 8)[0],
            start[3] + np.where(Y @ A[r] == 8)[0],
        ]
        for k, r1 in enumerate(T):
            M[j, k] = np.bincount(c[a, r1], minlength=R)
        Q = np.zeros((16, R))
        np.add.at(Q.T, c[a, T[0]], Z[T[0]] * 4 - 3 * A[r])
        res.append(Q)
        L.append(g)
    return M, np.array(res), np.array(L)


def tuples():
    return (
        [(k, 0, r) for k in range(9) for r in range(17)]
        + [(k, 1, r) for k, j in enumerate([8, 6, 5, 3, 0]) for r in range(j + 1)]
        + [(0, 2, 0)]
    )


def hit():
    def inc(W):
        h = np.sum(W * W, axis=1) // 4
        m = np.where(h == 4, 12, 8)
        return W @ A.T == m[:, None]

    return np.sum(inc(V[i]) & inc(Z[p]), axis=1)


def fixed(m, no, price=0, gap=0, mod=0):
    # orbit order P, X, U, Y
    d = np.array([0, 120.0 * m, m, no])
    lo = np.minimum(adj, np.arange(R))
    ok = ((sq >= 4) | (sq == 0)) & (i > 0) & (b > 0)
    mask = np.flatnonzero(ok & (lo == np.arange(R)))
    marg = d / n
    y0 = marg[i] * marg[b]
    x = cp.Variable(len(mask))
    K = sp.coo_matrix(
        (y0[ok], (np.flatnonzero(ok), np.searchsorted(mask, lo[ok]))), shape=(R, len(mask))
    ).tocsr()
    y = K @ x
    t = cp.Variable()
    D = [x >= t, t >= 0, cp.multiply(y[diag], n) == d]
    D += [y <= marg[i], y <= marg[b]]
    for a in range(1, 4):
        for r in range(1, 4):
            sel = (i == a) & (b == r)
            D += [mult[sel] @ y[sel] == d[a] * d[r]]
    E = 0
    for U, J in relation():
        keep = J != 0
        if not keep.any():
            continue
        L = U[keep][:, keep]
        f = 1 / np.sqrt(marg[J[keep]])
        L = L * f[:, None, None] * f[None, :, None]
        # trivial block contains y0
        if np.max(abs(L @ y0)) > 1.0e-5:
            continue
        M = L.reshape(-1, R)
        M[np.abs(M) < 1.0e-6] = 0
        F = cp.reshape(M @ y, L.shape[:2], order="C")
        D.append(F >> np.eye(len(L)) * t)
        E += 1
    if mod >= 1:
        vv = np.array([v0 for v0 in tuples() if mod == 1 or not all(v0)])
        tau = cp.Variable(len(vv), nonneg=True)
        degrees = np.array([960, 30, 1920])
        D += [cp.sum(tau) == 1, vv.T @ tau == marg[1:] * degrees, tau >= t / 200]
        hitp = hit()
        for a in range(1, 4):
            for r in range(1, a + 1):
                g = mult * hitp * (i == a) * (b == r)
                D.append(g @ y / 4320 == (vv[:, a - 1] * vv[:, r - 1]) @ tau)
        for a in range(1, 4):
            M, Q, g = caps(a)
            mark = cp.reshape(M.reshape(-1, R) @ y, (len(M), 3), order="C") / marg[a]
            k = mark[:, 0]
            h = mark[:, 1]
            l = mark[:, 2]
            D.extend([8 * h + l <= 16 - 2 * t, k + 4 * h <= 8 - 2 * t])
            res = cp.reshape(Q.reshape(-1, R) @ y, (len(M), 16), order="C") / marg[a]
            D.append(cp.norm(res, axis=1) <= np.sqrt(112) * (8 - k - t))
        # upper certificate conditional on one outer site
        D += [(mult * hitp * ((i == 3) & (b == 1) & (sq == 4))) @ y <= (1074 - 100 * t) * no]
    # The covariance has zero totals on each of the three base orbits.
    prob = cp.Problem(cp.Maximize(t), D)
    v = prob.solve(solver="CLARABEL", tol_gap_abs=1.0e-8, tol_gap_rel=1.0e-8, tol_feas=1.0e-8)
    print(
        "mode",
        mod,
        "m",
        m,
        "n",
        no,
        "score",
        matrix(0) @ d,
        "witness floor",
        v,
        prob.status,
        flush=True,
    )
    if y.value is not None:
        f = mult * hit()
        M = np.zeros((4, 4))
        np.add.at(M, (i, b), f * y.value / 4320)
        print(np.round(M[1:, 1:], 4), flush=True)
        np.savez(
            "scan/%d_%d_%d" % (m, no, mod), c=y.value, x=x.value, d=d, mask=mask, y0=y0, gap=v, M=M
        )


if __name__ == "__main__":
    fixed(19, 382, mod=2)
