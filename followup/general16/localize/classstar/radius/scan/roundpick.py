"""Round one candidate and fit an exact joint cap distribution."""

from prices import *
from fractions import Fraction as Q
import sympy as sy
from scipy.optimize import linprog


def rounded(m, N, D):
    f = np.load(f"scan/{m}_{N}_2.npz")
    d = f["d"].astype(np.int64)
    t = np.rint(f["c"] * mult * D).astype(np.int64)
    t = t[np.minimum(adj, np.arange(R))]
    t[diag] = d * D
    for a in range(1, 4):
        for j in range(1, a + 1):
            L = (i == a) & (b == j)
            w = L & (sq >= 4)
            if a == j:
                w &= adj == np.arange(R)
            r = np.argmax(w * t)
            assert w[r]
            t[r] += d[a] * d[j] * D - t[L].sum()
            t[adj[r]] = t[r]
    assert (t >= 0).all() and (t == t[adj]).all()
    return t, d


def fit(t, d, D):
    vv = np.array([v0 for v0 in tuples() if not all(v0)])

    def phi(v):
        return [1, *v, *[v[a] * v[l] for a in range(3) for l in range(a + 1)]]

    rows = np.array([phi(v) for v in vv], dtype=int).T
    h = hit()
    targ = [
        4320 * D,
        *list(d[1:] * np.array([8, 30, 135]) * D),
        *[int(((i == a) * (b == l) * t * h).sum()) for a in range(1, 4) for l in range(1, a + 1)],
    ]
    print("target", list(map(int, targ)))
    rng = np.random.default_rng(16)
    for it in range(100):
        prob = linprog(rng.standard_normal(len(vv)), A_eq=rows, b_eq=np.array(targ) / (4320 * D))
        assert prob.success
        ix = np.flatnonzero(prob.x > 1.0e-10)
        if len(ix) != len(targ):
            continue
        L = sy.Matrix(rows[:, ix])
        z = L.inv() * sy.Matrix(targ)
        if min(z) <= 0:
            continue
        assert L * z == sy.Matrix(targ)
        dist = [(*map(int, vv[j]), Q(int(w.p), int(w.q)) / D) for j, w in zip(ix, z)]
        print(dist)
        return dist
    raise RuntimeError


def main(m, N, D=10**8):
    t, d = rounded(m, N, D)
    dist = fit(t, d, D)
    with open(f"scan/proof{m}_{N}.txt", "w") as out:

        def line(*v):
            print(*v, file=out)

        line(D, *d[1:])
        for g in G:
            line(*g.ravel())
        for a in range(1, 4):
            line(*V[a])
            for g in np.load(f"lg{a}.npz")["h"]:
                line(*g.ravel())
            L = np.flatnonzero(i == a)
            line(len(L))
            for r in L:
                line(*Z[p[r]], t[r])
        line(len(dist))
        for k, r, w, v in dist:
            line(k, r, w, v.numerator, v.denominator)


if __name__ == "__main__":
    main(19, 382)
