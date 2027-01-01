from triples import *
from scipy import sparse as sp
from scipy.sparse.csgraph import connected_components
import cvxpy as cp
import sys

a = np.load(out / "sym.npz")
for k in a.files:
    globals()[k] = a[k]
W = len(u)
scale = np.bincount(c)
mr = np.bincount(x.ravel())
src = c[u]
dst = c[v]
edge = y[u, v]
good = allowed[src] & allowed[dst] & allowed[edge]
mate = x[anti[u], anti[v]]
assert np.array_equal(P[mate], P[jnt])


def transform(h):
    # Rows indexed by the orbits of G_{0,J[h]}. Entry of the compressed
    # invariant matrix on orbit indicators normalized to unit length.
    idx = table[h] - off[h]
    n = off[h + 1] - off[h]
    L = v[off[h] : off[h + 1]]
    rows = x[L]
    b = np.bincount(idx)
    M = b[:, None] / b
    A = sp.coo_matrix(
        (np.sqrt(M[:, idx]).ravel(), ((np.arange(n)[:, None] * n + idx).ravel(), rows.ravel())),
        shape=(n * n, W),
    ).tocsr()
    return n, L, A


def blocks(h, log=False):
    n, L, A = transform(h)
    rng = np.random.default_rng(10839 + h)

    def rand():
        w = rng.normal(size=W)
        r = (w + w[rev]) / np.sqrt(mr)
        B = (A @ r).reshape(n, n)
        assert np.max(abs(B - B.T)) < 1e-10
        return B

    R = rand()
    S = rand()
    U = rand()
    # Separate the irreducible components in this permutation module.
    E, V = np.linalg.eigh(R)
    D = V.T @ S @ V
    H = (abs(D) > 1e-9) | (abs(E[:, None] - E) < 1e-10)
    k, j = connected_components(sp.csr_matrix(H), directed=False)
    if log:
        print("split", h, n, k, end=" ", flush=True)
    for i in range(k):
        ix = np.where(j == i)[0]
        # a vector from the algebraic eigenspace and its images under S
        ww = V[:, ix[0]]
        Z = [ww]
        modes = np.unique(E[ix].round(9))
        for t in modes[1:]:
            a = ix[E[ix].round(9) == t]
            f = V[:, a] @ D[a, ix[0]]
            Z.append(f / np.linalg.norm(f))
        T = np.asarray(Z)
        assert np.linalg.norm(T @ U @ (np.eye(n) - T.T @ T)) < 1e-6
        if log:
            print(len(T), end=",")
        yield T, L, A
    if log:
        print()


def problem(size=17, use=3, root=(0,), target="anti"):
    ids = np.unique(P[good])
    m = len(ids)
    assert not np.isin(P[~good], ids).any()
    # variables scaled by pair degrees to keep typical values moderate
    scaleP = np.sqrt(scale[src] * scale[dst] * scale[edge])
    norm = np.minimum.reduce([np.sqrt(mr), scaleP])
    scaleP = norm[ids]
    a = cp.Variable(m, nonneg=True)

    def map1(keys, ids, k, sc):
        use = np.where(np.isin(keys, ids))[0]
        rows = np.searchsorted(ids, keys[use])
        return sp.coo_matrix((1 / sc[rows], (use, rows)), shape=(len(keys), k)).tocsr()

    F = map1(P, ids, m, scaleP)
    Xp = F @ a
    rows = x[0, J]
    pa = Xp[rows]
    print("variables", m, "root", root, flush=True)
    constraints = [pa[0] == 1]
    normal = x[J, J]
    constraints.append(Xp[normal] == pa)
    constraints.append(scale @ pa == size)
    r = np.arange(W)
    w = table[src, v]  # same y orbit by construction
    Z = sp.coo_matrix(
        (np.bincount(table.ravel(), minlength=W), (src, r)), shape=(len(J), W)
    ).tocsr()
    constraints.append(Z @ Xp == size * pa)
    constraints.append(Xp <= pa[edge])
    if use & 2:
        good2 = good & allowed[c[anti[u]]] & allowed[c[anti[v]]]
        ids2 = np.unique(Q[good2])
        assert not np.isin(Q[~good2], ids2).any()
        k = len(ids2)
        print("additional variables", k, flush=True)
        b = cp.Variable(k, nonneg=True)
        B = map1(Q, ids2, k, norm[ids2])
        Xq = B @ b
        arow = x[anti[0], J]
        constraints.extend(
            [
                Xq[normal] == Xp[arow],
                Xq[rows] == Xp[arow],
                Xq[arow] == Xp[arow],
                Z @ Xq == size * Xp[arow],
                Xq <= Xp,
                Xq >= Xp + Xp[mate] - pa[edge],
            ]
        )

    def S(M, d, t):
        Y = cp.reshape(M @ t, (d, d), order="C")
        return (Y + Y.T) * 0.5

    for h in root:
        for i, (V, L, A) in enumerate(blocks(h)):
            M = A.T @ np.kron(V, V).T
            M = M.T
            d = len(V)
            # condition on anchor or on both opposite anchors
            Y = S(M, d, Xp)
            U = S(M, d, pa[edge])
            if use & 2:
                Y2 = S(M, d, Xp[mate])
                J2 = S(M, d, Xq)
                constraints.extend([J2 >> 0, Y - J2 >> 0])
                if use & 1:
                    constraints.append(U - Y - Y2 + J2 >> 0)
            else:
                constraints.append(Y >> 0)
                if use & 1:
                    constraints.append(U - Y >> 0)
    objective = {"anti": pa[p], "odd": scale[10] * pa[10], "feas": 0}.get(target, 0)
    pro = cp.Problem(cp.Maximize(objective), constraints)
    ans = pro.solve(solver=os.getenv("SOL", "CLARABEL"), verbose=False)
    print("status", pro.status, "value", ans, flush=True)
    if pa.value is not None:
        print("counts", np.round(pa.value * scale, 5))
        print("at antipode", np.round(Xp.value[x[anti[0], J]] * scale, 5))
        np.savez(out / "sol", p=Xp.value, m=pa.value, q=Xq.value if use & 2 else None)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        for i in range(len(J)):
            list(blocks(i, True))
    else:
        problem(
            int(sys.argv[1]), int(sys.argv[2]), tuple(map(int, sys.argv[3].split(","))), sys.argv[4]
        )
