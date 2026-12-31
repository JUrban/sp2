"""Experimental conic relaxation of a weighted star."""

import os, sys, time
import numpy as np
from itertools import product, permutations, combinations_with_replacement
from pathlib import Path
import clarabel as cl
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "angular" / "atoms" / "search"))
from fit import g, tri, matrix

st = time.time()
TG = np.array(
    [
        0.5,
        0.291,
        0.20741875,
        0.1438075,
        0,
        -0.0625,
        -0.1249875,
        -0.2,
        -0.25,
        -0.3333325,
        -0.3745,
        -0.56297375,
        -0.6560325,
    ]
)


def mesh(H):
    n = len(H)
    M = (4.0 + H + H[:, None]) / (2 * np.sqrt((4.0 + H) * (4.0 + H[:, None])))
    B = {}
    reduce = int(os.getenv("SHORT", "0"))
    for i, j in combinations_with_replacement(range(n), 2):
        h = (H[i] + H[j]) * 0.5
        a = M[i, j]
        T = TG.copy()
        T[0] = a
        T[1:4] += 0.12 * h
        T[4] = 2 * a - 1.0
        T[10:] -= 0.15 * h
        for r, k in ((5, 15), (6, 7), (7, 4), (8, 3), (9, 2)):
            T[r] = 2 * k * a * a / (1 + (k - 1) * a) - 1
        if os.getenv("COMMON"):
            T[1:] = TG[1:]
        if reduce == 1:
            T = np.delete(T, [1, 6])
        if reduce == 2:
            T = np.delete(T, [1, 4, 6, 9])
        if reduce == 3:
            T = np.delete(T, [1, 4, 6, 8, 9])
        if os.getenv("IG"):
            T = np.sort(np.unique(np.r_[T, M.ravel()[M.ravel() < a - 1.0e-10]]))[::-1]
        assert np.all(np.diff(T) < 0) and T[-1] > -1.0
        B[i, j] = T
    return B


def build(H, prices=True, grad=8, steps=12, plug=False, f=None):
    n = len(H)
    p = (1 - H / float(os.getenv("WIDTH", "2"))) ** int(os.getenv("POWER", "4"))
    B = mesh(H)
    J = range(n)
    arcs = {}
    elem = []
    tops = {}
    for (i, j), t in B.items():
        arcs[i, j] = arcs[j, i] = np.arange(len(elem), len(elem) + len(t))
        tops[i, j] = tops[j, i] = len(elem)
        elem.extend((i, j, r) for r in t)
    u, v, t = np.array(elem).T
    u = u.astype(int)
    v = v.astype(int)
    L = len(t)
    R = []
    E = []
    for i, j, k in combinations_with_replacement(J, 3):
        b = np.array(list(product(arcs[j, k], arcs[k, i], arcs[i, j])))
        a, d, e = b.T
        good = 1 + 2 * t[a] * t[d] * t[e] - t[a] ** 2 - t[d] ** 2 - t[e] ** 2 >= -1.0e-10
        if i == j:
            good &= a <= d
        if j == k:
            good &= d <= e
        E.append(b[good])
        R.append(np.broadcast_to([i, j, k], b[good].shape))
    E = np.vstack(E)
    R = np.vstack(R)
    N = n + L + len(E)
    # arc and triple variable = total of ordered orbits, divided by 500 and 50000.
    # enumerate columns with multiplicity
    TCOL = (n + L) + np.tile(np.arange(len(E)), 6)
    I, Y, Z = np.concatenate([R[:, s] for s in permutations(range(3))]).T
    A, D, C = np.concatenate([E[:, s] for s in permutations(range(3))]).T
    # I opposite A, Y opposite D, Z opposite C
    pi, ei = np.arange(n), np.arange(L)
    pc = n + ei
    V = 500.0
    W = 50000.0
    m = lambda a, r, c, h: matrix(a, r, c, (h, N))

    def diag(i):
        return tri(i, i)

    psd = []
    linear = []
    eq = []
    rhs = []
    mult = np.where(u == v, 1.0, 2.0)
    v0 = V / np.sqrt(mult)

    def addpsd(X):
        X = X.tocsc()
        X.eliminate_zeros()
        psd.append(X / max(1, np.max(np.abs(X.data))))

    # degree zero includes all radial labels, no prescribed proportions
    deg = 16
    H0 = np.c_[np.ones(L), g(t, deg)]
    for j in range(deg + 1):
        size = tri(0, n)
        addpsd(m(p, diag(pi), pi, size) + m(v0 * H0[:, j], tri(u, v), pc, size))
    # optional prescribed fractions
    if f is not None:
        eq.append(m(1.0, pi, pi, n))
        rhs.extend(f)
    else:
        eq.append(m(1.0, pi * 0, pi, 1))
        rhs.append(1.0)
    # at a marked point
    w = (1 - t) * (1 + t)
    r = (t[A] - t[D] * t[C]) / np.sqrt(w[D] * w[C])
    P = np.c_[np.ones(len(A)), g(r, grad, 15)]
    B0 = np.zeros((n, N))
    for a in range(n):
        aa = np.flatnonzero((u == a) | (v == a))
        B0[a, a] = p[a]
        B0[a, pc[aa]] = V / mult[aa]
    if os.getenv("WIDE"):
        rat = np.maximum(0.0, 1 - H / float(os.getenv("WIDE"))) / p
    else:
        rat = np.ones(n)
    if os.getenv("PRIVATE"):
        threshold = float(os.getenv("PRIVATE", ".5"))
        rootconst = bool(os.getenv("ROOT"))
        rlist = np.r_[u, v]
        ll = np.r_[v, u]
        ee = np.r_[ei, ei]
        code = np.zeros((n, len(t)), int)
        ix = np.unique(
            np.column_stack([t[ee], rlist * (t[ee] > threshold)]), axis=0, return_inverse=True
        )[1]
        code[rlist, ee] = ix
        U = max(ix) + 1
        jj = code[I, C]
        kk = code[I, D]
        for l in range(grad + 1):
            h = tri(0, U + (l == 0) * (n if rootconst else 1))
            ec = m(p[ll] * V / 2.0, diag(ix), pc[ee], h)
            idx = tri(np.minimum(jj, kk), np.maximum(jj, kk))
            proj = m((W / 6) * np.where(jj == kk, 1.0, 0.5**0.5) * P[:, l], idx, TCOL, h)
            if l == 0:
                root = 1600
                ec += m(V * np.sqrt(2.0) * 0.5 * root, tri(ix, U + rlist * rootconst), pc[ee], h)
                ec += m(root**2, diag(U + pi * rootconst), pi, h)
            addpsd(ec + proj)
    else:
        single = os.getenv("SINGLE")
        free = os.getenv("FREE")
        for a in range(1 if single else n):
            aa = np.flatnonzero((u == a) | (v == a))
            if single:
                ids = np.ones(len(I), bool)
                aa = np.r_[ei, ei]
                who = np.r_[u, v]
                factor = V / 2.0 * rat[who]
            else:
                ids = I == a
                who = u[aa] + v[aa] - a
                factor = V / mult[aa] * rat[who]
            arcs_in = np.zeros(L, int)
            arcs_in[aa] = np.arange(len(aa)) if free else np.unique(t[aa], return_inverse=True)[1]
            U = max(arcs_in) + 1
            jj = arcs_in[C[ids]]
            kk = arcs_in[D[ids]]
            for l in range(grad + 1):
                h = tri(0, U + (l == 0))
                ec = m(rat[who] * p[who] * factor, diag(arcs_in[aa]), pc[aa], h)
                idx = tri(np.minimum(jj, kk), np.maximum(jj, kk))
                proj = m(
                    (W / 6)
                    * np.where(jj == kk, 1.0, 0.5**0.5)
                    * P[ids, l]
                    * rat[Y[ids]]
                    * rat[Z[ids]],
                    idx,
                    TCOL[ids],
                    h,
                )
                if l == 0:
                    root = 1600
                    ec += m(
                        np.full(len(aa), root * np.sqrt(2.0)) * factor,
                        tri(arcs_in[aa], U),
                        pc[aa],
                        h,
                    )
                    Ux = pi if single else np.array([a])
                    ec += m(root**2, np.full(len(Ux), diag(U)), Ux, h)
                addpsd(ec + proj)
    # upper for slices from the proven weight tests
    if not os.getenv("NOTAP"):
        for d, lim in [(1 / 8, 7040), (3 / 20, 7045), (1 / 5, 7070)]:
            rat = np.maximum(0, 1 - H / d) / p
            # (sum r_i p_i)*(pa n_a)/N <= lim f_a
            linear.append(
                m(lim - rat * p, pi, pi, n)
                - m(V * rat[v] / 2.0, u, pc, n)
                - m(V * rat[u] / 2.0, v, pc, n)
            )
    # direction inequalities for an arbitrary ordered pair
    if prices:
        # identical colors use symmetric counts for both orientations
        for l in range(L):
            i, j = u[l], v[l]
            pick = np.where((I == i) & (Y == j) & (C == l))[0]
            if not len(pick):
                continue
            a = t[l]
            c = Z[pick]
            uu = t[D[pick], None]
            vv = t[A[pick], None]
            theta = np.pi * np.arange(steps if i == j else 2 * steps + 1) / steps
            if i == j:
                theta = np.r_[theta, np.pi]
            lo = np.cos(theta) / np.sqrt(2 + 2 * a)
            hi = np.sin(theta) / np.sqrt(2 - 2 * a)
            s = lo + hi
            h = lo - hi

            def phi(z, delta):
                return np.maximum(0.0, 2 * np.maximum(z, 0) ** 2 - (1 + delta)) / (1 - delta)

            fr = phi(s * uu + h * vv, H[c, None] / 4.0) / p[c, None]
            budget = 1 - phi(s + h * a, H[i] / 4) - phi(h + s * a, H[j] / 4)
            nonzero = np.max(fr, axis=0) > 1.0e-12
            if not np.any(nonzero):
                continue
            k = np.flatnonzero(nonzero)
            b0 = budget[k]
            r, cc = np.nonzero(fr[:, k] > 0)
            linear.append(
                m(b0 * V / mult[l], np.arange(len(k)), np.full(len(k), pc[l]), len(k))
                - m(fr[r, k[cc]] * (W / 6), cc, TCOL[pick[r]], len(k))
            )
    return locals()


def run(d):
    N, psd, eq, linear, rhs, B0 = [d[k] for k in ("N", "psd", "eq", "linear", "rhs", "B0")]
    b = sparse.vstack([sparse.eye(N)] + linear).tocsc()
    b = sparse.diags(1 / np.maximum(np.asarray(abs(b).max(axis=1).toarray()).ravel(), 1.0)) @ b
    cones = [cl.ZeroConeT(len(rhs)), cl.NonnegativeConeT(b.shape[0])]
    dims = [int(np.sqrt(2 * a.shape[0])) for a in psd]
    cones += [cl.PSDTriangleConeT(k) for k in dims]
    A = sparse.vstack(eq + [-b] + [-a for a in psd]).tocsc()
    A.eliminate_zeros()
    y = np.zeros(A.shape[0])
    y[: len(rhs)] = rhs
    q = -B0.sum(axis=0) / 8000
    par = cl.DefaultSettings()
    par.max_threads = 1
    par.verbose = bool(os.getenv("VERBOSE"))
    par.tol_gap_abs = par.tol_gap_rel = par.tol_feas = float(os.getenv("TOL", "1.e-7"))
    par.max_iter = 140
    par.static_regularization_constant = 1.0e-10
    par.chordal_decomposition_enable = False
    print(
        "setup",
        N,
        len(rhs),
        b.shape[0],
        dims,
        "nnz",
        A.nnz,
        "sec",
        round(time.time() - st, 2),
        flush=True,
    )
    start = time.time()
    slv = cl.DefaultSolver(sparse.csc_matrix((N, N)), q, A, y, cones, par)
    res = slv.solve()
    x = np.array(res.x)
    n = d["n"]
    print(
        "fit",
        d["H"],
        res.status,
        round(-8000 * res.obj_val, 4),
        round(-8000 * res.obj_val_dual, 4),
        round(time.time() - start, 2),
        "f",
        np.round(x[:n], 4),
        "g",
        np.round(B0 @ x, 4),
        flush=True,
    )
    return x, res


if __name__ == "__main__":
    for label in sys.argv[1:] or ["0,.3"]:
        d = build(
            np.array(list(map(float, label.split(",")))),
            not os.getenv("NO"),
            int(os.getenv("DEG", "7")),
            int(os.getenv("STEPS", "12")),
        )
        x, r = run(d)
