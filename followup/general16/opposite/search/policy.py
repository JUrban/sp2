from opp import *


def knots(e, fmt=0):
    base = [
        4.0,
        4.06,
        4.22,
        4.5,
        4.78,
        5.3,
        5.75,
        6.1,
        6.34,
        6.47,
        6.55,
        6.8,
        7.12,
        7.5,
        7.85,
        8,
        8.25,
        8.5,
        8.67,
        9.0,
        9.6,
        10,
        10.8,
        11.3,
        12.0,
        12 + 16 * e,
    ]
    if fmt == 1:
        base = [
            4.0,
            4.2,
            4.71,
            5.5,
            6.0,
            6.44,
            6.52,
            6.8,
            7.5,
            8.0,
            8.5,
            9,
            9.6,
            10,
            11.22,
            12 + 16 * e,
        ]
    if fmt == 2:
        base = [
            4.0,
            4.3,
            4.7,
            5.5,
            6.15,
            6.52,
            7,
            8,
            8.5,
            9.6,
            10.0,
            11.25,
            12 + 16 * e,
        ]
    if fmt == 3:
        base = [
            4.0,
            4.1,
            4.71,
            5.5,
            6.0,
            6.44,
            6.52,
            6.8,
            7.5,
            8.0,
            8.5,
            8.55,
            9,
            9.6,
            10,
            11.22,
            12,
            12 + 16 * e,
        ]
    if fmt == 4:
        base = [
            4.0,
            4.05,
            4.2,
            4.71,
            5.5,
            6.0,
            6.38,
            6.44,
            6.5,
            6.52,
            6.7,
            7.5,
            7.98,
            8.0,
            8.48,
            8.5,
            8.55,
            9,
            9.6,
            10,
            11.22,
            12,
            12 + 16 * e,
        ]
    return np.unique(base)


def capL(D):
    return np.interp(
        D,
        [
            4,
            4.1,
            4.2,
            4.71,
            5,
            5.5,
            6,
            6.15,
            6.45,
            6.52,
            6.8,
            7,
            7.5,
            7.8,
            8,
            8.1,
            8.3,
            8.5,
            8.67,
            9,
            9.6,
            10,
            10.4,
            11.2,
            12,
            12.5,
        ],
        [
            497,
            430,
            370,
            330,
            265,
            186,
            128,
            100,
            90,
            88,
            70,
            63,
            45,
            36,
            29,
            25,
            20,
            16,
            12,
            8,
            5,
            4,
            3,
            2,
            2,
            1,
        ],
    )


def spl(D, K):
    L = np.searchsorted(K, D, side="right").clip(1, len(K) - 1)
    f = np.clip((D - K[L - 1]) / (K[L] - K[L - 1]), 0.0, 1.0)
    J = np.arange(len(D))
    ok = (D <= K[-1]) & (D >= K[0])
    return sparse.csr_matrix(
        (np.r_[(1 - f) * ok, f * ok], (np.tile(J, 2), np.r_[L - 1, L])),
        shape=(len(J), len(K)),
    )


def harmonic(Degree, K, edge, t, z):
    W = spl(edge, K).tocoo()
    g = np.array(list(P(z, 15, Degree))).T[W.row]
    row = np.repeat(W.row, Degree + 1)
    col = (W.col[:, None] * (Degree + 1) + np.arange(Degree + 1)).reshape(-1)
    Z = sparse.csr_matrix(
        ((W.data[:, None] * g).ravel(), (row, col)),
        shape=(len(edge), len(K) * (Degree + 1)),
    )
    Z.eliminate_zeros()
    return Z


def box(s, t, e):
    return np.maximum(-1, 1 - t / (8 - 0.5 * s)), np.minimum(
        1, 1 - (t - 4 * e**2) / (8 - 0.5 * s + 8 * e)
    )


def grid2(K, e, steps=1, nd=2):
    k = np.unique(
        np.r_[
            K,
            [
                a + (b - a) * t / steps
                for a, b in zip(K, K[1:])
                for t in range(1, steps)
            ],
        ]
    )
    r, t = np.triu_indices(len(k))
    p, q = k[r], k[t]
    ok = p + q <= 16 + 16 * e + 1.0e-10
    p = np.r_[p[ok], k[k <= 8 + 8 * e]]
    q = np.r_[q[ok], 16 + 16 * e - k[k <= 8 + 8 * e]]
    return gridpts(p, q, e, nd)


def gridpts(p, q, e, nd=2):
    u, v = box(p, q, e)
    x, y = box(q, p, e)
    idx = np.linspace(0, 1, nd)
    i, j = np.array(list(itertools.product(idx, idx))).T
    return np.column_stack(
        [
            np.tile(p, nd**2),
            np.tile(q, nd**2),
            (u + i[:, None] * (v - u)).ravel(),
            (x + j[:, None] * (y - x)).ravel(),
        ]
    )


def rule(D, K, pts, split=False):
    a, b, u, v = pts.T
    x = harmonic(D, K, a, b, u)
    y = harmonic(D, K, b, a, v)
    return (sparse.vstack([x, y]) if split else x + y).tocsr()


def loads(K, e, typ=0):
    D, M, G, H = model(p / "tapered" / "fit.npz")
    q = spl(D, K).T @ M
    k = spl(G.ravel(), K)
    r = np.roll(G, 1, axis=0).ravel()
    s = np.roll(G, 2, axis=0).ravel()
    if typ == 0:
        h = lambda x: np.maximum(0, (4 + 4 * e - x) / (4 * e)).clip(0, 1)
    if typ == 1:
        h = lambda x: (x <= 4 + 4 * e).astype(float)
    if typ == 2:
        h = lambda x: np.maximum(0, 1 - ((x - 4) / (4 * e)) ** 4)
    t = h(r) * h(s)
    W = k.T @ (2 * np.tile(H, 3) * t)
    W2 = k.T @ (2 * np.tile(H, 3) * t * t)
    return q, W, W2


def separate(e=0.01, D=6, fmt=0, steps=1, nd=2, split=False, price=0, typ=0, show=True):
    K = knots(e, fmt)
    x = grid2(K, e, steps, nd)
    U = rule(D, K, x, split)
    M, V, V2 = loads(K, e, typ)
    L = capL(K)
    z = np.zeros((len(K), D + 1))
    z[:, :] = V2[:, None]
    norm = z.copy()
    z[:, 0] += M * L**2 - 2 * L * V
    norm[:, 0] += M * L**2 + 2 * L * V
    scale = 1 / np.maximum((V2 + 1.0e4), 1.0e4)
    scale = np.repeat(scale * (1e7), D + 1)
    A = U @ sparse.diags(scale)
    rng = (0, None)
    if price == 1:
        rng = [
            (0, None if i == 0 or j != 0 else 0)
            for i in range(len(K))
            for j in range(D + 1)
        ]
    if price == 2:
        rng = [
            (0, None if K[i] < 6.44 or j != 0 else 0)
            for i in range(len(K))
            for j in range(D + 1)
        ]
    if price > 2:
        rng = [
            (0, None if K[i] <= price or j != 0 else 0)
            for i in range(len(K))
            for j in range(D + 1)
        ]
    r = linprog(
        z.ravel() * scale / 1e7,
        A,
        -np.zeros(A.shape[0]),
        (norm.ravel() * scale / 1e7)[None, :],
        [1.0],
        bounds=rng,
    )
    if not r.success:
        print(r.message, flush=True)
        return
    F = (r.x * scale).reshape(len(K), D + 1)
    if show:
        print("D", D, "e", e, "split", split, "n", len(x), "obj", r.fun)
        for i, k in enumerate(K):
            if F[i].max() < 1.0e-7:
                continue
            print(
                k,
                "emp",
                round(V[i] / max(1, M[i]), 1),
                "L",
                int(L[i]),
                "sum %.4g" % F[i].sum(),
                "B %.4g" % (F[i, 0] * L[i] ** 2),
                "price %.4g" % (2 * F[i, 0] * L[i] - F[i].sum()),
            )
    return r.fun, F


if __name__ == "__main__":
    separate(e=0.005, fmt=1, steps=3)
    for e in [0.001, 0.003, 0.005, 0.01, 0.02, 0.04]:
        for split, price in [(False, 0), (False, 1), (False, 2), (True, 0)]:
            v = separate(e=e, fmt=1, steps=3, price=price, split=split, show=False)
            print(e, split, price, v[0] if v else None, flush=True)
