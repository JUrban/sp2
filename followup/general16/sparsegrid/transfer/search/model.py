import numpy as np
from scipy import sparse as sp
from scipy.sparse.csgraph import connected_components
import cvxpy as cp
import os, sys, time

os.chdir("duplex")
ordr = ([0, 1, 4, 5, 7, 11, 14, 13, 9], [7, 0, 17, 9, 14, 4, 6, 5, 21, 11, 1, 13, 19, 16])


def blocks(i):
    for k, u in enumerate(ordr[i]):
        p = f"acc{i}-{u}.npz"
        if os.path.exists(p):
            f = np.load(p)
            for e in f.files:
                if e.startswith("W"):
                    yield k, u, int(e[1:]), f[e], f["z" + e[1:]]


def env(k, v):
    return int(os.getenv(k, v))


def real(k, v):
    return float(os.getenv(k, v))


m = env("M", 1)
n = env("N", 496)
parts = [dict(np.load(f"base{k}.npz")) for k in range(2)]
sep = len(parts[0]["x"])
h = np.load("common.npz")
alt, adj, cnt = [h[k] for k in ("alt", "adj", "cnt")]
L = len(alt)
ids = np.arange(L)
off = np.r_[parts[0]["off"][:-1], sep + parts[1]["off"]]


def both(k):
    return np.r_[parts[0][k], parts[1][k]]


I, J, K = both("I") + 15 * (ids >= sep), both("J") + 15 * (ids >= sep), both("k2")
mult = both("m")
X, Y, Z = [(both(k) >= 4320).astype(int) for k in ("x", "y", "z")]
iy = np.r_[np.zeros(8), np.ones(7), np.zeros(7), np.ones(15)].astype(int)
ix = (np.arange(37) >= 15).astype(int)
fx = np.r_[parts[0]["fx"], sep + parts[1]["fx"]]
pair = np.r_[0 + np.arange(15), off[22] + np.arange(22)]
diag = np.array([0, 22])
opp = np.array([2, 30])
assert (I[pair] == diag[ix]).all() and (J[pair] == np.arange(37)).all()
assert (X == ix[I]).all() and (Y == iy[I]).all() and (Y == ix[K]).all()


def make():
    def merge(a, b, mask):
        _, k = connected_components(
            sp.coo_matrix((np.ones(len(a)), (a, b)), shape=(L, L)), directed=False
        )
        ok = np.bincount(k, weights=~mask) == 0
        use = ok[k]
        u = np.full(L, -1, np.int32)
        w, z, u[use] = np.unique(k[use], return_index=True, return_inverse=True)
        return u, ids[use][z]

    def get(x, y, z):
        if env("NOFIVE", 0):
            return ~np.any(np.isin([x, y, z], [3, 6, 7, 8, 12, 13, 15, 19, 20, 23, 33, 34]), axis=0)
        return (
            (~np.isin(x, [3, 6, 8, 12, 15, 19, 23, 33]))
            & (~np.isin(y, [3, 6, 8, 12, 15, 19, 23, 33]))
            & (~np.isin(z, [3, 6, 8, 12, 15, 19, 23, 33]))
        )

    mask = get(I, J, K)
    for s, size in enumerate([m, n]):
        count = (
            (X == s).astype(int)
            + ((Y == s) & (I != diag[X]))
            + ((Z == s) & (J != diag[X]) & (K != diag[Y]))
        )
        mask &= count <= size
    rev = I[alt[adj[pair]]]
    assert (rev[rev] == np.arange(37)).all()
    r, b = merge(np.r_[ids, ids, pair], np.r_[adj, alt, pair[rev]], mask)
    pat = K == opp[Y]
    fy = alt[fx[alt]]
    fz = adj[fy[adj]]
    q, t = merge(
        np.r_[ids, ids, ids[pat]],
        np.r_[
            fx,
            adj,  # swaps the central pair where appropriate
            alt[fz[adj[pair[I[pat]]]]],
        ],
        (r >= 0)
        & (r[fx] >= 0)
        & (r[off[opp[X]] + I - 15 * X] >= 0)
        & (r[off[opp[X]] + J - 15 * X] >= 0),
    )
    p = np.array([m / 4320, n / 61440])
    s = np.array(
        [
            1.0,
            0.04,
            0.2,
            1,
            0.025,
            0.01,
            1,
            0.005,
            1,
            0.012,
            0.01,
            0.006,
            1,
            0.004,
            0.004,
            1,
            0.01,
            0.012,
            0.006,
            1,
            0.004,
            0.004,
            1,
            1,
            0.15,
            0.015,
            0.013,
            0.1,
            0.01,
            0.012,
            0.12,
            0.01,
            0.2,
            1,
            0.002,
            0.006,
            0.003,
        ]
    )
    s = s * np.where(ix == iy, 1, p[iy] / max(p))
    s[(ix == iy) & (ix == 0) & (~np.isin(np.arange(37), [0, 2]))] *= max(0.1, m / 16)
    cond = p[ix] * s
    # require scaling matching between the two directions of a pair
    cond[15:22] = cond[[8, 10, 9, 11, 12, 13, 14]]
    s = cond / p[ix]
    zz = (cond[I] * cond[J] * cond[K]) ** (2 / 3) / (p[X] * p[Y] * p[Z]) ** (1 / 3)
    for i, j in [(I, J), (J, I), (K, I)]:
        zz[np.isin(i, diag)] = cond[j[np.isin(i, diag)]]
    assert np.max(abs(zz[alt] - zz)) < 1e-10
    factors = zz[b]
    alias = {}
    kq = len(b)
    g = []
    for id0, a in enumerate(t):
        i, j, z = I[a], J[a], K[a]
        if i in (0, 22, 2, 30):
            c = j
        elif j in (0, 22, 2, 30) or z in (0, 22):
            c = i
        else:
            alias[id0] = kq
            kq += 1
            g.append(a)
            continue
        # triple x,-x,y
        idx = off[opp[X[a]]] + (c - 15 * X[a])
        assert I[idx] == opp[X[a]] and J[idx] == c and r[idx] >= 0
        alias[id0] = r[idx]
    q = np.array([alias.get(i, -1) for i in q])
    factors = np.r_[factors, np.minimum(zz[g], zz[fx[g]])]

    def mat(u):
        a = ids[u >= 0]
        j = u[a]
        return sp.coo_matrix((factors[j], (a, j)), shape=(L, kq)).tocsr()

    return mat(r), mat(q), r, q, factors, s, p


if __name__ == "__main__" and env("DEBUG", 0):
    F, H, r, q, f, s, p = make()
    print(F.shape, r[pair], q[pair], s, p)
    exit()


def model():
    F, H, r, q, f, s, p = make()
    print("m,n", m, n, "columns", len(f), flush=True)
    x = cp.Variable(len(f), nonneg=True)
    g = {}
    A = F[pair].multiply((1 / p[ix])[:, None]).tocsr()
    D = H[pair].multiply((1 / p[ix])[:, None]).tocsr()
    a = A @ x
    g["norm"] = a[diag] == 1
    k = ids[(q >= 0) & (q != r)]
    u, w = np.unique(np.array([r[k], q[k]]), axis=1, return_index=True)
    g["mark"] = cp.multiply(f[u[1]] / f[u[0]], x[u[1]]) <= x[u[0]]
    if env("UPPER", 0):
        k = ids[(r >= 0) & (r != r[pair[I]])]
        u = np.unique(np.array([r[pair[I[k]]], r[k]]), axis=1)
        g["bound"] = cp.multiply(f[u[1]] / f[u[0]], x[u[1]]) <= x[u[0]]
    for t, size in enumerate([m, n]):
        for c, B in enumerate([F, H]):
            M = sp.coo_matrix((mult * ((Z == t) / size), (I, ids)), shape=(37, L)).tocsr()
            M = (M @ B - B[pair]).multiply((1 / p[ix] / s)[:, None]).tocsr()
            M.eliminate_zeros()
            ok = np.diff(M.indptr) > 0
            g[f"c{t}{c}"] = M[ok] @ x == 0
    if env("EXTRA", 1):
        g["six"] = 378 * a[29] + 6 * a[30] <= 6
        k = ids[(I == 29) & (J == 29)]
        g["six2"] = (mult[k] @ F[k]) @ x <= 6 * p[1] * a[29]
        # At most 16 outer sites with y dot r=-1.5 for each inner root
        g["outer"] = 1024 * a[11] <= 16
        # At most 2 inner sites with y dot r=-1.5 for an outer y
        g["inner"] = 72 * a[18] <= 2
        for irel, count in [(11, 16), (18, 2)]:
            k = ids[J == irel]
            B = sp.coo_matrix((mult[k], (I[k], k)), shape=(37, L)).tocsr()
            M = (B @ F - count * F[pair]).multiply((1 / p[ix] / s / count)[:, None]).tocsr()
            M.eliminate_zeros()
            g["k%d" % irel] = M[np.flatnonzero(np.diff(M.indptr))] @ x <= 0
    for i in [0, 1]:
        wids = (slice(sep), slice(sep, L))[i]
        for h, k, l, W, z in blocks(i):
            z = z + 15 * i
            if h >= env(f"UPTO{i}", 21):
                continue
            for c in [0, 1, 2]:
                if c == 1 and h >= env("COMP", 20):
                    continue
                M = [F - H, F[pair[K]] - F, H][c][wids]
                M.eliminate_zeros()
                mask = [r[pair[z]] >= 0, z != diag[i], q[pair[z]] >= 0][c]
                if c == 0:
                    mask &= z != opp[i]
                if c == 2:
                    mask &= z != opp[i]
                b = np.where(mask)[0]
                if not len(b):
                    continue
                zz = z[b]
                v = np.sqrt(1 / (p[iy[zz]] if c == 1 else p[i] * s[zz]))
                if h == 0:
                    v /= np.sqrt(1 + cnt[zz] * (p[iy[zz]] if c == 1 else s[zz]))
                mat = W[b][:, b]
                T = sp.csr_matrix((mat * np.outer(v, v)[:, :, None]).reshape(len(b) ** 2, -1)) @ M
                T.eliminate_zeros()
                if T.nnz:
                    g[f"psd{i}-{k}-{l}-{c}"] = cp.reshape(T @ x, (len(b), len(b)), order="C") >> 0
    print("built", len(g), flush=True)
    y = cp.multiply(cnt, a)
    alpha = real("ALPHA", 1 / 35)
    beta = (1 - 35 * alpha) / 168
    gamma = real("GAMMA", 0.0)
    score = (
        -m * y[7] / 2
        + m * y[13] * alpha
        + n * y[34] * (beta / 2)
        + gamma * (m * y[14] - n * y[35] / 32)
    )
    scale = real("S", 10.0)
    if env("ONLY", 0):
        score = -x[0]
    if env("NOODD", 0):
        g["odd"] = y[[7, 13, 14, 34, 35, 36]] == 0
    prob = cp.Problem(cp.Maximize(score / scale), list(g.values()))
    val = prob.solve(
        solver="CLARABEL",
        tol_gap_abs=1e-8,
        tol_gap_rel=1.0e-8,
        tol_feas=1.0e-8,
        verbose=bool(env("VERBOSE", 0)),
    )
    print(prob.status, val * scale, "gap", val * scale + 16 * m + n - 512, flush=True)
    if a.value is not None:
        print("p", y.value)
        print("max errors", np.max([np.max(c.violation()) for c in g.values()]))
        np.savez(
            os.getenv("OUT", f"p{m}-{n}"),
            x=x.value,
            X=F @ x.value,
            Y=H @ x.value,
            p=r,
            q=q,
            **{k: c.dual_value for k, c in g.items()},
        )


if __name__ == "__main__":
    model()
