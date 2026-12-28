from drl import *
from find import make
from scipy.optimize import linprog


def bound(s, D, Q, step, Mmax=4195):
    u, v = D.bw(Q) * D.iw / step
    d = u * D.g - v
    C = np.bincount(D.pair, weights=D.sq * v, minlength=s.n) + np.bincount(
        D.diag, weights=d[D.kx], minlength=s.n
    )
    # relax the triangle distribution, keeping a mass cap for each fixed edge
    z = np.bincount(D.ix, weights=d[D.idx], minlength=s.no) / D.norb
    wt = D.weight
    score = np.maximum(0, z[D.ix])
    cap = np.bincount(D.iu, weights=wt * score, minlength=s.n)
    U = cap + C
    order = np.lexsort((-score, D.iu))
    bins, Ct = np.unique(D.iu[order], return_counts=True)
    total = np.zeros(s.n)
    offset = 0
    for i, k in zip(bins, Ct):
        L = order[offset : offset + k]
        a = wt[L]
        b = np.diff(np.minimum(np.cumsum(a), Mmax - 2), prepend=0)
        total[i] = score[L] @ b
        offset += k
    B = C + total
    R = make(s.blocks)
    J = R[2] / R[3]
    mi = s.isok

    def opt(x):
        b = linprog(
            -np.ones(sum(mi)),
            -np.vstack([J[mi, 1:].T, x[mi]]),
            np.r_[np.ones(s.n - 1), x[0]],
            bounds=(0, None),
            options=dict(primal_feasibility_tolerance=1.0e-9),
        )
        if not b.success:
            return b.message
        return round(1 - b.fun, 7)

    print(
        "p+",
        max(z),
        sum(z > 0.0) / s.no,
        "pair",
        C[0],
        C[mi].max(),
        np.median(C[mi]),
        "residual cap",
        total.max(),
        np.median(total[mi]),
        "max",
        max(B[mi]),
        "LP",
        opt(B),
    )
    return C, z, B


if __name__ == "__main__":
    s = Scheme()
    for fn in sys.argv[1:]:
        r = np.load(fn)
        g = float(r["g"])
        V = r["V"]
        step = float(r["step"])
        D = DR(s, g)
        D.x[:] = r["x"]
        U = D.affine(V, step)
        Z = D.project(2 * U - V)
        Q = Z - (2 * U - V)
        print(fn, D.x @ s.cnt, "p0", s.size, "error", np.linalg.norm(Z - U))
        bound(s, D, Q, step)
