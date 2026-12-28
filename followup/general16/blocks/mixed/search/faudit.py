from repair_m import *


def repair(s, C, z, M=4096, verb=False, even=False, minodd=15 / 16):
    A, d = symmetric(s)
    R = (s.q, s.cost, A, d)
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
    G = sparse.vstack(
        [
            G,
            np.r_[
                (R[1][mi] % (2 if list(s.blocks) == [2, 2, 6, 6] else 1) != 0).astype(float),
                np.zeros(len(v)),
            ],
        ]
    )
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
            X @ (d % (2 if list(s.blocks) == [2, 2, 6, 6] else 1) != 0),
            "pair raw",
            X @ C,
            "triple raw",
            (M - 2) * (z[s.orbit[idx]] @ opt.x[sum(mi) :]),
        )
    return opt


if __name__ == "__main__":
    s = Multi([int(k) for k in sys.argv[1]])
    C, z = raw(s, sys.argv[2] + ".npz")
    t = tm()
    repair(s, C, z, M=int(sys.argv[3]), verb=True, minodd=float(sys.argv[4]))
    print("time", tm() - t, flush=True)
