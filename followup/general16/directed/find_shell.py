"""Search for a three-set shell and projected-partner certificate."""

import os, sys, json
from pathlib import Path
from time import time
import numpy as np
from scipy import sparse
import cvxpy as cp

home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parent / "cone"))
import fit as co
from fit import FACES, terms, gang

sys.path.insert(0, str(home.parents[1] / "solo16/annulus/defects"))
import find_joint as fj

W, V = 4320, 61440


def sca(d):
    a, b, c = np.array([fj.grids(d, i) for i in range(3)])
    return a, np.sqrt(a * c), c


def split(d, cut, ell=0.00027, sigma=0.006, grid=121, mode=0, slack=0, U0=0):
    A, B, C = sca(d)
    x = cp.Variable((6, d + 1))
    a = cp.multiply(x[0], A)
    b = cp.multiply(x[1], B)
    h = cp.multiply(x[2], C)
    r = cp.multiply(x[3], A)
    s = cp.multiply(x[4], A)
    w = cp.multiply(x[5], B)
    # a(uu),b(ut),h(tt),r(pp),s(pu),w(pt)
    cons = [
        x[3:, 1::2] == 0,
        cp.SOC(
            x[0, 1::2] + x[2, 1::2] - slack,
            cp.vstack([x[0, 1::2] - x[2, 1::2], 2 * x[1, 1::2]]),
            axis=0,
        ),
    ]
    for j in range(0, d + 1, 2):
        Q = cp.bmat(
            [[x[0, j], x[4, j], x[1, j]], [x[4, j], x[3, j], x[5, j]], [x[1, j], x[5, j], x[2, j]]]
        )
        if not j:
            Q += sigma / A[0] * np.array([[1, 1, 0], [1, 1, 0], [0, 0, 0]])
        cons.append(Q >> np.eye(3) * slack)
    Dp = 2 * cp.sum(r)
    Du = cp.sum(a)
    Dt = cp.sum(h)
    P0 = W - U0
    p1 = 2 * (a[0] * U0 + s[0] * P0 + b[0] * V)
    p2 = 2 * (s[0] * U0 + r[0] * P0 + w[0] * V)
    p3 = 2 * (b[0] * U0 + w[0] * P0 + h[0] * V)
    cons += [p3 - Dt == 1]
    s0 = U0 * (Du - p1 * 0.5) + P0 * (Dp - p2 * 0.5) + V * (Dt - p3 * 0.5)
    q = p2 - Dp
    p = p1 - Du - q
    kap = (480 * ell - 1) / 72
    tb = gang(np.array([0.0, 1.0, 2.0]) / 4, d)
    ub = cp.hstack([0, kap / 2, 0])
    cons.extend([tb @ r <= ub - slack * 1.0e-3, tb @ s <= ub - slack * 1.0e-3])
    tb = gang(np.arange(4) / np.sqrt(24), d)
    cons.append(50 * tb @ w <= 50 * cp.hstack([0, 0, -ell / 4, -kap / 4]) - slack * 1e-3)
    t = np.array([-2.0, -1.0, 0.0, 1.0, 2.0])
    sig = gang(t / 4, d) @ a - cp.hstack([0, 0, 0, kap, 0])
    if not mode & 1:
        cons.append(sig <= -slack * 1.0e-3)
    z = (np.cos(np.arange(grid + 1) * np.pi / grid) + 1) / 2.0
    r0 = np.r_[-np.sqrt(24) + z * (np.sqrt(24) + 1 - cut), 0.0, 1.0, 2.0, 3.0]
    u = np.r_[-6 + z * (8 - cut), 1.0, 2.0, 3.0, 4.0]
    g1 = gang(r0 / np.sqrt(24), d) @ b
    g2 = gang(u / 6, d) @ h
    cons.extend(
        [
            50 * g1[:-2] <= -slack * 1.0e-3,
            50 * (g1[-2] + ell / 2) <= -slack * 1.0e-3,
            50 * (g1[-1] + kap / 2) <= -slack * 1.0e-3,
            1000 * g2[:-1] <= -slack * 1.0e-3,
            1000 * (g2[-1] - ell) <= -slack * 1.0e-3,
        ]
    )
    return s0 + p * U0, q, p, a, b, h, cons, sig, x


def settings(alpha=41.54, ell=0.0007, pen=0.18, mark=0.009, ko=2.05, ke=4.0, db=0.11):
    return alpha, ell, pen, mark, ko, ke, db


def polytope(low, high, dmin, dmax):
    return sorted(
        set(
            (a, b)
            for a, b in [(u, v) for u in (low, high) for v in (dmin, dmax)]
            + [(u, W - u) for u in (low, high)]
            + [(W - v, v) for v in (dmin, dmax)]
            if low <= a <= high and dmin <= b <= dmax and a + b <= W
        )
    )


def fit(
    c=1.875,
    X=3.25,
    H=4,
    L=4,
    k=5,
    d=22,
    N=8,
    sp=6,
    sh=0.006,
    U=3400,
    U1=4320,
    dmin=2,
    dmax=420,
    tan=25,
    slack=8e-7,
    tol=2e-8,
    grid=80,
    pr=1,
    cfg=settings(),
    maxit=30,
    convex=False,
    mode=1,
):
    t0 = time()
    alpha, ell, pen, mark, ko, ke, db = cfg
    K = co.Kernel(c, X, k, L)
    K.prog(2300, 0, H, i=0, tol=tol, hh=0.04)
    b0, b1, p, x, y, z, C, sig, xx = split(
        d, c, ell, sigma=sh, mode=mode, grid=grid, U0=0, slack=slack
    )
    C += K.A[:-3]
    G, P = co.mesh(22, N)
    T = np.r_[FACES, c + (X - c) * G.ravel()]
    B, _ = K.diagco(T)
    R, E, D = terms(T)
    V0 = gang(-T / 4, d) * sca(d)[0][None, :]
    B1 = np.column_stack([B, V0, (ke * E + ko * D) / W])
    B1[:4, -1] -= np.array([0, (480 * ell - 1) / 72, 0, 0])
    if not mode & 1:
        B1[:4, -d - 2 :] = 0
    Cdi = np.einsum("ij,kjd->kid", P, B1[4:].reshape(N, 23, -1), optimize=True)
    B1 = np.vstack([B1[:4], Cdi.reshape(N * 23, -1)])
    di = sparse.csr_matrix(B1[:, :-1])
    var = cp.hstack((K.var, xx[0]))
    off = co.offdata(K, sp)
    m = K.Mat[0][0, 0]
    step = (
        pen
        - p
        - (ke * 2160 + ko * 19440 / 43) / W
        + m
        + cp.sum(K.lam[1:])
        - K.h @ np.array([631.8, 2160, 19440 / 43])
    )
    h0 = cp.sum(K.h) + (ke + ko) / W
    cost = cp.Variable()
    vertices = polytope(U, U1, dmin, dmax)
    C += [h0 <= sh if convex else h0 >= sh]
    for u, delta in vertices:
        E0 = (
            b0
            + u * (step + (u - 1) * K.lam[0])
            + delta * (db + b1 + W * h0 - alpha)
            + (sh - h0) * (delta**2 if convex else 2 * delta * tan - tan**2)
            - (W - delta) * H * K.h[0]
            + mark * (W - delta - u)
        )
        C += [cost >= E0 / max(100, u, 8 * delta)]
    pobj = cp.Minimize(
        float(os.getenv("OBJ", ".01"))
        * (cost + 2.0e-8 * cp.sum_squares(xx) + 1.0e-8 * sum(cp.trace(B) for B in K.Mat))
    )
    C += [cp.abs(xx) <= 16, b1 >= -40, b0 / W <= 25, b0 / W >= -25]
    # g, h cuts
    idx = np.arange(len(B1))
    T = list(np.where((idx < 4) | ((idx - 4) % 23 == 0) | ((idx - 4) % 23 == 22))[0])
    idx = np.arange(len(off))
    m = k + L + 1
    Y = list(
        np.where(
            ((idx % m == 0) | (idx % m == m - 1))
            & (((idx // m) % m == 0) | ((idx // m) % m == m - 1))
        )[0][:: max(1, sp * sp // 20)]
    )
    for it in range(maxit):
        prob = cp.Problem(
            pobj,
            C + [di[T] @ var <= -tol - B1[T, -1], sparse.csr_matrix(off[Y]) @ K.offvar <= -tol],
        )
        try:
            prob.solve(
                solver="CLARABEL",
                tol_gap_abs=2.0e-8,
                tol_gap_rel=2.0e-8,
                tol_feas=2.0e-9,
                max_threads=1,
                static_regularization_constant=float(os.getenv("REG", "1e-11")),
                dynamic_regularization_delta=1.0e-10,
                dynamic_regularization_eps=1.0e-16,
                max_iter=105,
                direct_solve_method="faer",
            )
        except Exception as e:
            print("solver error", e, it, X, flush=True)
            return None
        if cost.value is None:
            print("bad", prob.status)
            return
        dy = di @ var.value + B1[:, -1]
        oy = off @ K.offvar.value
        eig = min(np.linalg.eigvalsh(g.value)[0] for g in K.Mat)
        if pr > 1:
            print(
                "it",
                it,
                prob.status,
                len(T),
                len(Y),
                "cost",
                round(float(cost.value), 6),
                "max",
                dy.max(),
                oy.max(),
                "eig",
                eig,
                flush=True,
            )
        slgood = True
        for j, ar in [(1, y.value), (2, z.value)]:
            A = np.sqrt(24) if j == 1 else 6
            # extrema from roots of derivative
            loc = np.linspace(-4.899 if j == 1 else -6, j - c, 20001)
            crit = gang(loc / A, d) @ ar
            if crit[0] > -slack * 5.0e-4 / (50 if j == 1 else 1000):
                C.append(
                    (50 if j == 1 else 1000) * gang(np.array([loc[0] / A]), d) @ [None, y, z][j]
                    <= -slack * 0.001
                )
                slgood = False
            ix = (
                np.nonzero(
                    (crit[1:-1] >= crit[:-2])
                    & (crit[1:-1] >= crit[2:])
                    & (crit[1:-1] > -slack * 5.0e-4 / (50 if j == 1 else 1000))
                )[0]
                + 1
            )
            if len(ix):
                slgood = False
                C.append(
                    (50 if j == 1 else 1000) * gang(loc[ix] / A, d) @ [None, y, z][j]
                    <= -slack * 0.001
                )
        if max(dy.max(), oy.max(), -eig) < -tol * 0.005 and slgood:
            break
        for ids, errors, nadd in [(T, dy, 14), (Y, oy, 55)]:
            avail = np.argsort(-errors)
            add = [j for j in avail if errors[j] > -tol * 0.5 and j not in ids][:nadd]
            ids.extend(add)
        if max(dy.max(), oy.max()) < 0 and slgood:
            break
    if pr:
        print(
            "ret",
            c,
            X,
            H,
            k,
            L,
            d,
            U,
            "cost",
            round(float(cost.value), 6),
            prob.status,
            "ell",
            round(ell * 1e5, 2),
            "sqp",
            np.round([b0.value, b1.value, p.value], 4),
            "h",
            K.h.value.round(6),
            "la0",
            round(K.lam.value[0] * 4320, 4),
            "norm",
            round(abs(xx.value).max(), 4),
            "time",
            round(time() - t0, 2),
            "nodes",
            it,
            "tight",
            max(oy.max(), dy.max()),
            "agree",
            slgood,
            flush=True,
        )
    return (
        K,
        np.array(
            [
                x.value,
                y.value,
                z.value,
                *[xx.value[j] * sca(d)[jj] for j, jj in [(3, 0), (4, 0), (5, 1)]],
            ]
        ),
        [float(cost.value), b0.value, b1.value, p.value],
    )


def produce(X, H, U, U1, dmin, dmax, k, L, sp, tol, convex, tan=25, bias=0):
    K, table, info = fit(
        X=X / 100,
        H=H,
        U=U,
        U1=U1,
        dmin=dmin,
        dmax=dmax,
        k=k,
        L=L,
        sp=sp,
        tol=tol * 1e-9,
        convex=bool(convex),
        tan=tan,
        pr=2,
        cfg=settings(pen=0.18 + bias * 1e-3),
    )
    row = co.export(K, [X, H, U, U1, dmin, dmax, k, L, sp, tol, convex, tan, bias])
    table[1, 1::2] /= np.sqrt(24)
    table[3:, 1::2] = 0
    row["shell"] = [[round(1e17 * float(x)) for x in col] for col in table]
    return row


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    row = produce(*map(int, sys.argv[2:]))
    dest.write_text(json.dumps(row) + "\n")
