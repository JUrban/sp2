from powdr import *
from find import make, linprog


def syspair(s):
    Q = s.q
    k = s.k
    n = s.length
    _, c, A, M = make([k] * n)
    J = np.ravel_multi_index(Q.T, (k + 2,) * n)
    X = sum(
        A[np.ix_(J, np.ravel_multi_index(Q[:, p].T, (k + 2,) * n))] for p in permutations(range(n))
    )
    return Q, c[J], X, M[J] * factorial(n)


def repair(s, C, z, M=4096, verb=False, even=False, minodd=15 / 16):
    R = syspair(s)
    J = R[2] / R[3]
    mi = s.isok & ((R[1] % 2 == 0) if even else True)
    idx = s.index[s.active]
    T = s.T[idx]
    idx = idx[mi[T].all(1)]
    T = s.T[idx]
    inv = np.cumsum(mi) - 1
    v = inv[T]
    book = sparse.csr_matrix(
        (np.ones(v.size) / 3, (v.ravel(), np.repeat(np.arange(len(v)), 3))), shape=(sum(mi), len(v))
    )
    K = sparse.hstack([sparse.eye(sum(mi)), -book])
    G = sparse.hstack([sparse.csr_matrix(J[mi, 1:].T), sparse.csr_matrix((s.n - 1, len(v)))])
    vA = np.r_[np.ones(sum(mi)), np.zeros(len(v))]
    G = sparse.vstack([G, np.r_[R[1][mi] % 2, np.zeros(len(v))]])
    obj = np.r_[C[mi] + 1, (M - 2) * z[s.orbit[idx]]]
    opt = linprog(
        -obj,
        -G,
        np.r_[np.ones(s.n - 1), -minodd],
        sparse.vstack([K, vA]),
        np.r_[np.zeros(sum(mi)), M - 1],
        bounds=(0, None),
        method="highs-ds",
        options=dict(primal_feasibility_tolerance=1.0e-9, dual_feasibility_tolerance=1.0e-9),
    )
    if not opt.success:
        print("fail", opt.message)
        return
    bound = 1 + C[0] - opt.fun
    print(
        "repair",
        M,
        "excess",
        round(bound - M, 9),
        "target",
        round(bound, 9),
        "dual cost",
        -opt.eqlin.marginals[-1],
        "nnz",
        sum(opt.x > 1e-5),
        flush=True,
    )
    if verb:
        X = np.zeros(s.n)
        X[mi] = opt.x[: sum(mi)]
        d = np.where(s.q > s.blocks, s.blocks / 4, s.q).sum(1)
        print(
            "odd",
            X @ (d % 2),
            "pair raw",
            X @ C,
            "triple raw",
            (M - 2) * (z[s.orbit[idx]] @ opt.x[sum(mi) :]),
        )
    return opt


def raw(s, fn):
    r = np.load(fn)
    g = float(r["g"])
    V = r["V"]
    step = float(np.ravel(r["step"])[0])
    D = Move(s, g)
    D.x[:] = r["x"]
    U = D.affine(V, r["step"])
    Z = D.project(2 * U - V)
    Q = Z - (2 * U - V)
    print(fn, D.x @ s.cnt, "error", np.linalg.norm(Z - U), flush=True)
    u, v = D.bw(Q) * D.iw / step
    d = u * D.g - v
    C = np.bincount(D.pair, weights=D.sq * v, minlength=s.n) + np.bincount(
        D.diag, weights=d[D.kx], minlength=s.n
    )
    z = np.bincount(D.ix, weights=d[D.idx], minlength=s.no) / D.norb
    return C, z


if __name__ == "__main__":
    s = Power()
    for fn in sys.argv[1:]:
        C, z = raw(s, fn)
        t = tm()
        repair(s, C, z, verb=True)
        print("time", tm() - t, flush=True)
