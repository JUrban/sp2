"""One-star primal model on two spheres, for restricted angular supports only."""

from mixcost import gang, np, sparse, cp, time, sys, os, combinations_with_replacement, permutations
from both import cases


def build(q, a, mode=0):
    b = len(q)
    h = len(a)
    M = b * h
    d = np.arange(M)
    u = 1 - q
    cap = 0.5 - 0.5 * np.outer(u, u)
    normal = np.sqrt(np.outer(q, q))
    # mode0: nodes as inverted, mode1: normalized angular + cutoff, mode2: physical lengths
    if mode == 1:
        x = a * normal[..., None]
        x[..., -1] = cap
    elif mode == 2:
        x = 0.5 * (q[:, None, None] + q[None, :, None]) - np.outer(q, q)[..., None] * (1 - a)
        x = np.minimum(x, cap[..., None])
    else:
        x = a[None, None, :] + cap[..., None] - 0.5
    ok = x >= -normal[..., None] + 1.0e-6
    edges = np.empty((b, b, h), int)
    nex = 0
    for i, j in combinations_with_replacement(range(b), 2):
        edges[i, j] = edges[j, i] = np.arange(nex, nex + h)
        nex += h
    a0 = np.array(list(combinations_with_replacement(d, 3)))
    i, j, k = (a0 // h).T
    v, u, t = (a0 % h).T
    T = x[i, j, t]
    U = x[i, k, u]
    V = x[j, k, v]
    Z = (q[i] * q[j] - T * T) * (q[i] * q[k] - U * U) - (q[i] * V - U * T) ** 2
    a0 = a0[(Z >= -1.0e-10) & ok[i, j, t] & ok[i, k, u] & ok[j, k, v]]
    a1 = np.vstack(
        [np.column_stack([a0[:, p], np.arange(len(a0))]) for p in permutations(range(3))]
    )
    a1 = np.unique(a1, axis=0)
    i, j, k = (a1[:, :3] // h).T
    v, u, t = (a1[:, :3] % h).T
    l = a1[:, -1]
    T = x[i, j, t]
    U = x[i, k, u]
    V = x[j, k, v]
    Z = (q[i] * V - T * U) / np.sqrt((q[i] * q[j] - T * T) * (q[i] * q[k] - U * U))
    return locals()


def captest(T, U, V, Q, R, W, L=8.0, r=15, n=16):
    A = 0.5 * (Q + R) + T
    B = 0.5 * (Q + R) - T
    S = U + V
    W2 = 2 * W - 1
    val = S.clip(0) ** 2
    rank = (A > (15.0 / 16)) & ((T <= 0.0) | (A >= 1.0))
    P = [np.maximum(0, val - A) / np.where(rank, 1.0, W2)]
    H = [np.where(rank, 15 * (1 - A), A).clip(0)]
    P.append((S.clip(max=0) ** 2 - A).clip(0) / W2)
    H.append(A)
    P.append(((U - V) ** 2 - B).clip(0) / W2)
    H.append(2 * B)
    for K in range(3, 10):
        P.append(((K - 1) * val - K * A).clip(0))
        H.append((K - 2) * (K - 1 - K * A).clip(0))
    for slope in [16.0, 64.0, 256.0]:
        P.append((1 + slope * (S - 1)).clip(0))
        c = 1.0 - 1.0 / slope
        hh = c * c / (2 * A)
        upper = np.where(
            hh > 0.500001,
            np.minimum(16, np.floor(1 / np.maximum(2 * hh - 1, 1.0e-8) + 1.0e-6)),
            1.0e8,
        )
        H.append(upper)
    return np.stack(P, 1), np.stack(H, 1)


def setup(q, a, m=10, mode=0, strength=0, N=7000.0):
    st = time.time()
    R = build(q, a, mode)
    x, i, j, k, v, u, t, T, U, V, l, Z, edges, nex, b, h, M, normal, ok = (
        R[nm] for nm in "x i j k v u t T U V l Z edges nex b h M normal ok".split()
    )
    print("model", nex, len(l), max(l) + 1, "angles", a, "colors", q, flush=True)
    y = cp.Variable(b, nonneg=True)
    p = cp.Variable(nex, nonneg=True)
    r = cp.Variable(max(l) + 1, nonneg=True)
    C = []
    if not ok.all():
        C.append(p[edges[~ok]] == 0)

    def mat(A, s):
        return cp.reshape(A, (s, s), order="C")

    g = gang(x / normal[..., None], 24, 16)
    assert g.shape == (b, b, h, 25) and np.allclose(g[..., 1], x / normal[..., None])
    ev = p[edges.ravel()]
    for deg in range(25):
        U1 = mat(
            cp.sum(cp.reshape(cp.multiply(g[..., deg].ravel(), ev), (b * b, h), order="C"), axis=1),
            b,
        ) + cp.diag(y / N)
        if deg:
            C.append(5000 * U1 >> 0.0)
        else:
            Y = cp.reshape(y, (b, 1), order="C")
            C.append(5 * cp.bmat([[U1, Y], [Y.T, np.ones((1, 1))]]) >> 0.0)
    gg = gang(Z, m, 15)
    for e in range(b):
        ix = i == e
        F = (j[ix] * h + t[ix]) * M + (k[ix] * h + u[ix])
        E = p[edges[e].ravel()]
        ok2 = np.flatnonzero(ok[e].ravel())
        for d in range(m + 1):
            A = sparse.csr_matrix((gg[ix, d], (F, l[ix])), shape=(M * M, r.shape[0]))
            W = mat(A @ r, M) + cp.diag(E / N)
            W = W[np.ix_(ok2, ok2)]
            if d:
                C.append((100.0 if d < 5 else 2600.0) * W >> 0.0)
            else:
                G = cp.reshape(E[ok2], (len(ok2), 1), order="C")
                C.append(20 * cp.bmat([[W, G], [G.T, cp.reshape(y[e], (1, 1), order="C")]]) >> 0.0)
    if strength:
        J, H = captest(T, U, V, q[i], q[j], q[k])
        uv, first = np.unique(edges[i, j, t], return_index=True)
        for jj in range(J.shape[1]):
            use = J[:, jj] > 1.0e-11
            if not np.any(use):
                continue
            base = edges[i[use], j[use], t[use]]
            A = sparse.csr_matrix((J[use, jj], (base, l[use])), shape=(nex, r.shape[0]))
            sel = np.isin(uv, np.unique(base)) & (H[first, jj] < 10000.0)
            C.append(5 * (N * A[uv[sel], :] @ r - cp.multiply(H[first[sel], jj], p[uv[sel]])) <= 0)
    w = cp.Parameter(b, nonneg=True)
    prob = cp.Problem(cp.Maximize(w @ y), C)

    def run(obj):
        w.value = obj
        prob.solve(
            solver="CLARABEL",
            max_threads=1,
            max_iter=130,
            tol_gap_abs=1.0e-8,
            tol_gap_rel=1.0e-8,
            tol_feas=1.0e-8,
        )
        print(
            "score",
            round(prob.value * N, 4),
            "w",
            obj,
            "n",
            np.round(y.value * N, 3),
            "time",
            round(time.time() - st, 2),
            prob.status,
            "resid",
            max(float(np.max(k.violation())) for k in C),
            flush=True,
        )
        if os.getenv("SHOW"):
            print("pairs", np.round(p.value[edges] * N, 4), flush=True)
        return y.value * N, p.value[edges] * N

    return run


def grid(j):
    if j < 4:
        return cases(j)
    x = np.r_[-0.91, -0.625, -0.405, -0.375, -0.25, -0.2, -0.125, -0.0625, 0.115, 0.197, 0.205, 0.5]
    if j == 4:
        return x
    if j == 5:
        return np.delete(x, [4, 6, 9])
    if j == 6:
        return np.delete(x, [3, 8])
    if j == 7:
        return np.r_[-0.92, -0.625, -0.4, -0.203, -0.0625, 0.115, 0.197, 0.5]
    return np.sort(np.r_[x, -0.5, 0.0, 0.25, 0.4999])


if __name__ == "__main__":
    j, st, mode, degree = map(int, sys.argv[1:5])
    delta = float(sys.argv[5])
    q = np.array([1.0, 4.0 / (4.0 + delta)]) if delta else np.ones(1)
    go = setup(q, grid(j), degree, mode, st)
    if not delta:
        go(np.ones(1))
    else:
        for zz in sys.argv[6:]:
            go(np.array([1.0, float(zz)]))
