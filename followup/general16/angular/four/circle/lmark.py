"""Two marked lines, numerical search. Anchor product chosen positive."""

from lines import *
from blocks import reduce


def oriented(V, n):
    if n == 4:
        perms = actions
    else:
        perms = np.array(list(permutations(range(3))))
    ind = []
    expanded = []
    for p in perms:
        for h in product((-1, 1), repeat=n - 1):
            v = (1,) + h
            idx = V[:, p]
            P = idx * np.array([v[i] * v[j] for i, j in edges[: len(p)]])
            # Identify the signs of the first edge by orienting the second mark.
            flip = orient(P[:, 0]).astype(int)
            P[:, [0, 2] if n == 3 else [0, 2, 4]] *= flip[:, None]
            ind.append(np.arange(len(V)))
            expanded.append(P)
    return np.hstack(ind), np.vstack(expanded), 1 / len(ind)


def sign(x, y):
    # Choose the sign of a probe by the first nonzero product.
    return np.where(x == 0, orient(y), orient(x))


def attach(A, top):
    r = A.r
    I, V, iwt = oriented(r.V, 3)
    J, Q, jwt = oriented(r.rep, 4)
    H = g(reduce(*signed(Q.T, r.t)), top, 14)
    assert np.max(abs(H)) < 1.00001
    for a0 in range(r.m):
        a = a0 + 1 if r.t[a0] else 0
        L = np.flatnonzero(V[:, 0] == a)
        a1, a2 = V[L, 1:].T
        labels = sorted(set((int(s * b), int(s * c)) for b, c, s in zip(a1, a2, sign(a1, a2))))
        m = {x: i for i, x in enumerate(labels)}

        def indices(b, c):
            s = sign(b, c).astype(int)
            return s, np.array([m[x] for x in zip(s * b, s * c)])

        dy, k = indices(a1, a2)
        U = np.flatnonzero(Q[:, 0] == a)
        b, c, d, e = Q[U, 1:5].T
        y, i = indices(b, c)
        z, j = indices(d, e)
        for h in range(top + 1):
            l = int(labels[0] == (0, 0) and h % 2)
            v = k >= l
            f = (i >= l) & (j >= l)
            n = len(m) - l
            size = n * (n + 1) // 2
            D = smat(ix(k[v] - l, k[v] - l), I[L[v]], iwt, (size, r.kt))
            Hh = H[h, U] * jwt * (y * z if h % 2 else 1.0) * off(i, j)
            C = smat(ix(i[f] - l, j[f] - l), J[U[f]], Hh[f], (size, r.kq))
            C.eliminate_zeros()
            A.block(
                ("anc", a0, h),
                n,
                join([zero(size, r.m), D, C * (A.N - 3)]),
                0.0,
                eye(n),
                r.m**3 / (max(A.N * 0.4**h, 1.0) ** 0.35),
                1 / r.m**3,
            )


def main():
    key, N, D = map(int, sys.argv[1:4])
    r = Lines(grids[key])
    A = Model(r, N)
    top = int(os.getenv("ANCHOR", "12"))
    attach(A, top)
    if os.getenv("INPUT"):
        Z = np.load(os.environ["INPUT"])
        assert np.array_equal(Z["rep"], r.rep)
        A.check(Z["q"])
        return
    full(A, D)
    from axis import solve

    solve(A)


if __name__ == "__main__":
    main()
