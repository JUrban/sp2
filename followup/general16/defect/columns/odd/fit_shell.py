"""Joint discovery of the degree-22 polynomial and a test at 500 unpaired vectors.
Optimize first with the original endpoint costs. Only the shell is retained."""

import sys, json
import numpy as np
from itertools import combinations_with_replacement
from pathlib import Path
import cvxpy as cp
import scipy.linalg as la
from functools import cache

home = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(home))
sys.path.insert(0, str(home.parents[2] / "solo16/annulus/defects"))
from find_joint import Q as Rat, parts, interp, residue
from fit_binary import gang, terms, average, marks


@cache
def common(k, grid):
    free, scale, V, cols, p0, q0, sl = residue(k, 27, 100000)
    A = np.asarray(V, float) / scale[:, None]
    Y, R = np.linalg.qr(A[:, 1:])
    center = A[:, 0] - Y @ (Y.T @ A[:, 0])
    B = np.eye(len(free) + 1)
    B[1:, 1:] = la.inv(R)
    B[1:, 0] = -B[1:, 1:] @ (Y.T @ A[:, 0])
    mat = []
    for group in parts(cols):
        A = interp(group) @ B
        z = np.cos(np.linspace(0, np.pi, grid + 1))
        M = np.polynomial.polynomial.polyval(z, A).T
        mat.append(M / np.linalg.norm(M, axis=1)[:, None])
    return free, scale, V, cols, Y, center, B, mat, np.array([p0, q0, sl], float) @ B


def assemble(
    R,
    W,
    high,
    D=5,
    mode=2,
    rank=8,
    edge=2.0e-6,
    pr=False,
    nsh=22,
    grid=121,
    lambda0=0.006,
    inner=3.0e-5,
):
    # Contact test without a target (return best price). Other modes test the inherited energy.
    T = np.array([-2.0, -1.0, 0.0, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5])[: 9 if high else 8]
    d = len(T)
    sig = np.array([0.075, 0.045, 0.04, 0.05, 0.08, 0.10, 0.18, 0.38, 0.9])[:d]
    ii, jj, kk = np.array(list(combinations_with_replacement(range(d), 3))).T
    t, u, v = T[ii], T[jj], T[kk]
    ok = 4 * (t * t + u * u + v * v) + 2 * t * u * v <= 64.000001
    i, j, k = ii[ok], jj[ok], kk[ok]
    t, u, v = T[i], T[j], T[k]
    # normalized local matrices
    Q = 4 - T * T / 4

    def fields(i, j, k):
        z = (-T[k] - T[i] * T[j] / 4) / np.sqrt(Q[i] * Q[j])
        P = [np.ones(len(z)), z]
        for l in range(1, D):
            P.append(((2 * l + 13) * z * P[l] - l * P[l - 1]) / (l + 13))
        return P

    F = [fields(*q) for q in [(i, j, k), (j, k, i), (k, i, j)]]
    FM = (average(t, u, v) + average(u, v, t) + average(v, t, u)) / 3
    H = cp.Variable(3, nonneg=True)
    lam = cp.Variable(8)
    theta = cp.Variable(len(marks), nonneg=True)
    cons = [lam >= 0]
    mats = [cp.Variable((d + (l == 0),) * 2, symmetric=True) for l in range(D + 1)]
    for K in mats:
        cons.append(K >> edge * np.eye(K.shape[0]))
    Y = mats[0]
    L = [Y[1:, 1:], *mats[1:]]

    def el(M, i, j):
        return cp.vec(M, order="C")[d * i + j]

    off = FM @ theta
    for p, (x, y) in enumerate([(i, j), (j, k), (k, i)]):
        for l, M in enumerate(L):
            off = off + cp.multiply(F[p][l] * sig[x] * sig[y] / 3, el(M, x, y))
    bal = cp.Variable(d)
    cons.append(off + (bal[i] + bal[j] + bal[k]) / 3 <= -edge)
    kd = 2 * cp.multiply(sig, Y[0, 1:]) + cp.multiply(sig**2, sum(cp.diag(m) for m in L))
    A = gang(-T / 4, 7)[:, 1:] @ lam[1:] - lam[0]
    inc = sum((cp.multiply(T == 1.5, theta[a]) for a in range(len(marks))))
    diag = np.array(terms(T)).T @ H + kd + A - inc
    ep = cp.Variable()
    N = 4170 if mode == 3 else 3900
    Dc = max(0, N / 4 - 135 * W / 256) ** 2 / 1.024 if high else 0
    Padd = 0
    total = cp.sum(H)
    S = 0

    k = nsh
    free, scale, VV, cols, Y0, center, Bp, mat, wt = common(k, grid)
    y = cp.Variable(len(free))
    zz = cp.hstack((1.0, y))
    p, q, s = wt @ zz
    F0 = cp.reshape(Y0 @ y + center, (3, k + 1), order="C")
    for j in range(k + 1):
        a, b, c = F0[:, j]
        if j == 0:
            a = a + lambda0 / 0.006
        cons.append(cp.SOC(a + c - 2 * inner, cp.hstack((a - c, 2 * b))))
    for rows in mat:
        cons.append(rows @ zz >= inner)
    V = (T * T - 1) * (T * T - 4) * (0.25 - T * T / 20 + 11 * T / 80)
    J = np.array([[float(f(Rat(int(-2 * t), 2))) for f, g, h in cols] for t in T]) @ Bp
    J[T <= 1] = 0
    M2 = (6 * np.array(terms(T))[1] + 0.62 * np.array(terms(T))[2]) / 4320 - 0.0002135 * V
    M2[T <= 1] = 0
    cons.append(43.2 * total + q <= 33.767)
    cons.append(100 * lambda0 <= total + 6.62 / 43.2)
    diag = diag + 100 * (J @ zz + M2)
    S = 100 * s
    Padd = 100 * (-p + 1.189 + 0.18 + 0.0002135 * 1710 - 3 - 0.62 * 4.5 / 43)

    cons.extend(diag - (r - 2) * bal <= -edge for r in (R, W))
    cost0 = Y[0, 0] + cp.sum(lam[1:]) - np.array([631.8, 2160, 19440 / 43]) @ H + Padd
    B = S - Dc * H[1] + rank * marks[:, 0] @ theta
    cons.extend(ep >= cost0 + (r - 1) * lam[0] + B / r for r in (R, W))
    prob = cp.Problem(cp.Minimize(ep + 1.0e-9 * sum(cp.trace(K) for K in mats)), cons)
    try:
        prob.solve(
            solver="CLARABEL",
            tol_gap_abs=1.0e-7,
            tol_gap_rel=1.0e-8,
            tol_feas=1.0e-9,
            max_threads=1,
            static_regularization_constant=1.0e-9,
            dynamic_regularization_delta=1.0e-10,
            dynamic_regularization_eps=1.0e-16,
            max_iter=80,
            direct_solve_method="faer",
        )
    except Exception as exc:
        print(R, W, high, mode, rank, "failed", exc, flush=True)
        return
    if ep.value is None:
        return

    print(
        "RES",
        R,
        W,
        high,
        rank,
        k,
        lambda0,
        "qsp",
        *np.round([q.value, s.value, p.value], 5),
        "cost",
        ep.value,
        "h",
        H.value.round(5),
        "price",
        np.round(J @ zz.value, 5),
        "th",
        theta.value.round(5),
        flush=True,
    )
    table = [[None] * 3 for _ in range(k + 1)]
    for j, w in zip(free, (Bp @ zz.value)[1:], strict=True):
        table[j % (k + 1)][j // (k + 1)] = round(float(w) * 10**13)
    return table


if __name__ == "__main__":
    table = assemble(500, 500, 0, nsh=22, grid=701)
    assert table is not None
    Path("shell.json").write_text(json.dumps(table) + "\n")
