from couple import *
from itertools import product


def gen2(H, deg=15, grid=17):
    # same size per pair, but endpoints exact
    d = base(H, deg, angles=np.linspace(-1, 0.5, grid))
    tmax = (4 + H[:, None] + H) / (2 * np.sqrt((4 + H[:, None]) * (4 + H)))
    if os.getenv("RESCALE"):
        r = tmax[d["i"], d["j"]]
        t = (1 + r) * (d["t"] + 1) / 1.5 - 1
        assert np.min(np.diff(t.reshape(-1, grid), axis=1)) > 0.0
        d["t"] = t
        d["G"] = g(t, deg)
        for l in range(1, len(d["psd"])):
            d["psd"][l] = (
                d["diag"] + C * d["Z"].multiply(np.r_[np.zeros(len(H)), d["G"][:, l - 1]])
            ) / max(1, C / np.sqrt(15.0) ** (1.0 + (l - 1) * 0.6))
    else:
        d = gen(H, deg, grid)
    return d


def enumerate3(d):
    i, j, n, t = [d[k] for k in ["i", "j", "n", "t"]]
    index = {
        (a, b): np.flatnonzero((i == min(a, b)) & (j == max(a, b)))
        for a in range(n)
        for b in range(n)
    }
    vv = []
    rr = []
    for a, b, c in combinations_with_replacement(range(n), 3):
        v = np.array(list(product(index[b, c], index[a, c], index[a, b])))
        x, y, z = t[v.T]
        good = 1 + 2 * x * y * z - x * x - y * y - z * z >= -1.0e-10
        if a == b:
            good &= v[:, 0] <= v[:, 1]
        if b == c:
            good &= v[:, 1] <= v[:, 2]
        vv.append(v[good])
        rr.append(np.broadcast_to([a, b, c], (good.sum(), 3)))
    return np.vstack(vv), np.vstack(rr)


def append3(data, extras, N, kmax=8, depth=7):
    H, p, i, j, s, k, t, mult, n = [data[z] for z in ("H", "p", "i", "j", "s", "k", "t", "b", "n")]
    # For each triple, three entries of v give the edges opposite each vertex in root.
    v, root = enumerate3(data)
    cells = len(v)
    print("pairs", len(i), "triples", cells, "total", s + cells, flush=True)

    def pad(A):
        return sparse.hstack([A, sparse.csc_matrix((A.shape[0], cells))])

    psd = [pad(g) for g in data["psd"]]
    lin = [pad(g) for g in extras]
    eq = []
    sig = None
    if os.getenv("SIG"):
        sig = np.array([float(z) for z in os.getenv("SIG").split(",")])
        assert len(sig) == n and abs(sig.sum() - 1) < 1.0e-8
        target = N * sig
        L = np.eye(n) - sig[:, None]
        eq.append(pad(sparse.csc_matrix(L[1:]) @ data["L"]))
        for a in range(n):
            pair = matrix(
                mult * (target[a] - p[i] * (i == a) - p[j] * (j == a)) / (N - 2),
                np.arange(len(t)),
                k,
                (len(t), s),
            )
            v1 = matrix(
                -((root == a).ravel().astype(float)) / 3.0,
                v.ravel(),
                np.repeat(np.arange(cells), 3),
                (len(t), cells),
            )
            eq.append(sparse.hstack([pair, v1]))
            q = (
                data["left"]((j == a) * 1.0, (i == a) * 1.0)
                + sparse.diags((p * (np.arange(n) == a) - target[a]) / C) @ data["L"]
            )
            # only upper triangle of pair totals
            eq.append(pad(q.tocsr()[: a + 1]))
    else:
        pair = matrix(mult * (N - p[i] - p[j]) / (N - 2), np.arange(len(t)), k, (len(t), s))
        v1 = matrix(-1 / 3.0, v.ravel(), np.repeat(np.arange(cells), 3), (len(t), cells))
        eq.append(sparse.hstack([pair, v1]))
        if os.getenv("ROWS", "1") == "1":
            eq.append(
                pad(
                    data["left"](np.ones_like(t), np.ones_like(t))
                    + sparse.diags((p - N) / C) @ data["L"]
                )
            )
    x = v
    y = np.roll(v, -1, axis=1)
    z = np.roll(v, 1, axis=1)
    w = (1 - t) * (1 + t)
    R = np.sqrt(np.clip(w[y] * w[z], 0.0, None))
    q = np.clip((t[x] - t[y] * t[z]) / np.maximum(R, 1.0e-10), -1.0, 1.0)
    P = np.concatenate(
        [np.ones(q.shape + (1,)), g(q.ravel(), max(1, kmax), 15).reshape(q.shape + (-1,))], axis=2
    )
    for a in range(n):
        arcs = np.flatnonzero((i == a) | (j == a))
        adj = i + j - a
        axs = np.flatnonzero(root.ravel() == a)
        target = axs // 3
        yrows = y.ravel()[axs]
        zrows = z.ravel()[axs]
        w0 = P.reshape(-1, kmax + 1)[axs]
        for l in range(kmax + 1):
            # Use d+1 angular functions, with radial differences through d2
            D = max(0, depth - l // 2)
            step = int(os.getenv("EXTRA", str(depth)))
            d2 = min(step - l // 2, D)
            B = np.polynomial.chebyshev.chebvander((4 * t + 1) / 3, D)
            if d2 >= 0:
                B = np.column_stack(
                    [B] + [B[:, : d2 + 1] * (adj[:, None] == c) for c in range(1, n)]
                )
            B = B * (w ** (0.5 * l))[:, None]
            Q = np.linalg.svd(B[arcs], full_matrices=False)
            X = np.zeros_like(B)
            if Q[1][-1] < 1.0e-15:
                X = X[:, : np.sum(Q[1] > 1.0e-15)]
            X[arcs] = Q[0][:, : X.shape[1]]
            if l:
                X[t <= -1] = 0.0
            tf = pack(X[:, :, None] * X[:, None, :])
            dg = sparse.csr_matrix((tf.T * (p[adj.clip(0, n - 1)])[None, :]))
            dg = sparse.hstack([sparse.csc_matrix((dg.shape[0], n)), dg])
            M = X[yrows, :, None] * X[zrows, None, :]
            co = pack(0.5 * (M + M.transpose(0, 2, 1))) * w0[:, l, None] / 3.0
            cr = sparse.csr_matrix(co.T) @ matrix(
                1.0, np.arange(len(target)), target, (len(target), cells)
            )
            scale = max(1.0, N / (1.3 + 3 * l) ** (1.0 + l * 0.42))
            psd.append(sparse.hstack([dg, (N - 2) * cr]) / scale)
    return dict(
        data,
        s=s + cells,
        old=s,
        cost=np.r_[data["cost"], np.zeros(cells)],
        psd=psd,
        eq=eq,
        triples=v,
        colors=root,
    ), lin


def run():
    H = np.array([float(z) for z in os.getenv("H", "0,.3").split(",")])
    data = gen2(H, int(os.getenv("DEG", 16)), int(os.getenv("GRID", 17)))
    for opts in sys.argv[1:]:
        print("Starting", opts, flush=True)
        a = extra(data, opts)
        if os.getenv("BASE"):
            solve(data, a)
        N = int(os.getenv("N", 7300))
        data2, ax = append3(data, a, N, int(os.getenv("K", 8)), int(os.getenv("DEPTH", 6)))
        s, q = solve2(data2, ax, bool(os.getenv("VERBOSE")))
        if os.getenv("SAVE"):
            np.savez(
                os.getenv("SAVE") + opts,
                s=s,
                x=q.x,
                **{v: data2[v] for v in ["i", "j", "t", "H", "p", "triples", "old", "colors"]},
            )


if __name__ == "__main__":
    run()
