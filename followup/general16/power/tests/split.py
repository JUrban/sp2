"""Numerical upper relaxation with disjoint allocation of vertices of angular triples."""
from scipy import sparse

from poly import np, os, sys, mesh, matrix, tri, g, run, combinations_with_replacement


def fork(H, steps=12, deg=8, center=0):
    n = len(H)
    X = float(os.getenv("WIDTH", "2"))
    p = (1 - H / X) ** int(os.getenv("POWER", "4"))
    os.environ["COMMON"] = "1"
    T0 = mesh(np.array([0.0]))[0, 0]
    M = (4.0 + H + H[:, None]) / (2 * np.sqrt((4.0 + H) * (4.0 + H[:, None])))
    t = np.sort(np.unique(np.r_[T0, M.ravel()]))[::-1]
    if os.getenv("ODD"):
        t = np.sort(np.unique(np.r_[t, np.array(list(map(float, os.getenv("ODD").split(","))))]))[
            ::-1
        ]
    nt = len(t)
    # radius labels for pairs
    j, k = np.triu_indices(n)
    J, L = np.nonzero(M[j, k, None] >= t[None, :] - 1.0e-10)
    U, V = j[J], k[J]
    mult = np.where(U == V, 1.0, 2.0)
    P = n + np.arange(len(U))
    # Unique angular triangles
    A = np.array(list(combinations_with_replacement(range(nt), 3)))
    a, b, c = t[A].T
    A = A[1 + 2 * a * b * c - a * a - b * b - c * c >= -1.0e-10]
    # one total per orbit and several root choices for each distinct angle
    Q = n + len(P) + np.arange(len(A))
    vals = []
    for i, ang in enumerate(A):
        for m in range(3):
            if m > 0 and ang[m] == ang[m - 1]:
                continue
            v, z, y = ang[(m + np.arange(3)) % 3]
            for r in range(n):
                if max(t[z], t[y]) > M[r, -1] + 1.0e-9:
                    continue
                vals.append((i, v, z, y, r, m, int(sum(ang == v))))
    ix, a, b, c, r, slot, count = np.array(vals, int).T
    W = Q[-1] + 1 + np.arange(len(ix))
    N = int(W[-1] + 1)
    # variables f_i, G(pair ordered orbit)/500, Q and W(triple ordered orbit)/300000
    gscale = 500.0
    zscale = 300000.0

    def m(a, r, c, h):
        return matrix(a, r, c, (h, N))

    def diag(i):
        return tri(i, i)

    psd = []
    linear = []
    eq = []
    rhs = []

    def addpsd(X):
        X = X.tocsc()
        X.eliminate_zeros()
        psd.append(X / max(1, np.max(np.abs(X.data))))

    def equality(X, target=None):
        Y = X.tocsc()
        row = np.maximum(1.0, np.asarray(np.abs(Y).max(axis=1).toarray()).ravel())
        eq.append(sparse.diags(1.0 / row) @ Y)
        rhs.extend(np.zeros(len(row)) if target is None else target / row)

    # orbit constraints
    ind = np.r_[True, (np.diff(ix) != 0) | (np.diff(slot) != 0)].cumsum().astype(int) - 1
    apos = np.flatnonzero(np.r_[True, np.diff(ind) != 0])
    equality(m(1.0, ind, W, len(apos)) - m(1.0, ind[apos], Q[ix[apos]], len(apos)))
    F = np.arange(n)
    equality(m(1.0, F * 0, F, 1), np.ones(1))
    # projected psd
    h = np.sqrt(1 - t * t)
    vert = np.ones((len(a), deg + 1))
    vert[:, 1:] = g((t[a] - t[b] * t[c]) / (h[b] * h[c]), deg, 15)
    B0 = np.zeros((n, N))
    for R in range(n):
        I = r == R
        j = np.flatnonzero(t < M[R, -1] + 1.0e-9)
        block = len(j)
        code = np.zeros(nt, int)
        code[j] = np.arange(block)
        E = np.r_[np.flatnonzero(U == R), np.flatnonzero(V == R)]
        O = U[E] + V[E] - R
        B0[R, R] = p[R]
        np.add.at(B0[R], P[E], gscale / 2.0)
        if center > 0:
            # exact W(t) sum matching assigned endpoints in link
            Y = m(gscale / 2 * (center - p[R] - p[O]), code[L[E]], P[E], block)
            Y -= m(zscale * count[I] / 6, code[b[I]], W[I], block)
            Y -= m(zscale * count[I] / 6, code[c[I]], W[I], block)
            equality(Y)
        for l in range(deg + 1):
            rows = tri(0, block + (l == 0))
            Z0 = m((gscale / 2) * p[O], diag(code[L[E]]), P[E], rows)
            loc1 = code[b[I]]
            loc2 = code[c[I]]
            Z0 += m(
                zscale * count[I] / 3 * vert[I, l] * np.where(loc1 == loc2, 1.0, 0.5**0.5),
                tri(np.minimum(loc1, loc2), np.maximum(loc1, loc2)),
                W[I],
                rows,
            )
            if l == 0:
                norm = 1800.0
                Z0 += m(gscale * norm * 2 ** (-0.5), tri(code[L[E]], block), P[E], rows) + m(
                    norm**2, [diag(block)], [R], rows
                )
            addpsd(Z0)
    # central psd
    G = np.c_[np.ones(nt), g(t, 18)]
    for l in range(G.shape[1]):
        addpsd(
            m(p, diag(F), F, tri(0, n))
            + m(gscale * G[L, l] / np.sqrt(mult), tri(U, V), P, tri(0, n))
        )
    if not os.getenv("NOTAP"):
        for d, lim in [(1 / 8, 7040), (3 / 20, 7045), (1 / 5, 7070)]:
            rat = np.maximum(0, 1 - H / d) / p
            linear.append(
                m(lim - rat * p, F, F, n)
                - m(gscale * rat[V] / 2.0, U, P, n)
                - m(gscale * rat[U] / 2.0, V, P, n)
            )
    if steps:
        for i, s in enumerate(t):
            mask = a == i
            ii = np.flatnonzero(mask)
            theta = np.pi * np.arange(steps + 1) / steps
            lo = np.cos(theta) / np.sqrt(2 + 2 * s)
            hi = np.sin(theta) / np.sqrt(2 - 2 * s)
            alpha = lo + hi
            beta = lo - hi

            def phi(z, w):
                return np.maximum(0, 2 * np.maximum(z, 0) ** 2 - 1 - w) / (1 - w)

            A1 = t[b[ii], None]
            A2 = t[c[ii], None]
            c1 = H[r[ii], None] / 4
            dr = (
                (phi(A1 * alpha + A2 * beta, c1) + phi(A1 * beta + A2 * alpha, c1))
                * 0.5
                / p[r[ii], None]
            )
            subset = np.flatnonzero(np.max(dr, axis=0) > 1.0e-12)
            if not len(subset):
                continue
            ax, k0 = np.nonzero(dr[:, subset] > 0)
            v0 = ii[ax]
            m0 = len(subset)
            aux = m(dr[ax, subset[k0]] * zscale * count[v0] / 3, k0, W[v0], m0)
            # endpoints
            d1 = alpha + s * beta
            d2 = beta + s * alpha
            cc = np.flatnonzero(L == i)

            def debt(Z):
                return 0.5 * (phi(d1, H[Z, None] / 4) + phi(d2, H[Z, None] / 4))

            u0 = 1 - debt(U[cc]) - debt(V[cc])
            j1, k1 = np.indices((len(cc), m0))
            main = m(gscale * u0[j1, subset[k1]].ravel(), k1.ravel(), P[cc[j1]].ravel(), m0)
            linear.append(main - aux)
    return locals()


if __name__ == "__main__":
    for label in sys.argv[1:] or ["0,.3"]:
        d = fork(
            np.array(list(map(float, label.split(",")))),
            int(os.getenv("STEPS", "12")),
            int(os.getenv("DEG", "7")),
            float(os.getenv("FIX", "0")),
        )
        x, r = run(d)
