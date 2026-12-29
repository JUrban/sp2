"""Search for inequalities for the contact alphabet with improved angular prices. No part of verification."""

import sys, json
import numpy as np
from itertools import combinations_with_replacement
from pathlib import Path
import cvxpy as cp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fit_binary import terms, gang, marks, average


def assemble(R, W, high, D=5, mode=4, rank=8, edge=2.0e-6, pr=True):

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
    N = 3900
    Dc = max(0, N / 4 - 135 * W / 256) ** 2 / 1.024 if high else 0
    total = cp.sum(H)
    cons.append(total <= 0.757)
    V = (T * T - 1) * (T * T - 4) * (0.25 - T * T / 20 + 11 * T / 80)
    M2 = (6 * np.array(terms(T))[1] + 0.182 * np.array(terms(T))[2]) / 4320 - 0.00015372 * V
    diag = diag + 100 * np.where(
        T > 1,
        np.array([0, 0, 0, 0, 16731, 0, -92319, -258290, -390345], float)[:d] * 1.0e-6 + M2,
        0,
    )
    S = 14200.0
    Padd = 100 * (0.404 + 0.823 + 0.125 + 0.00015372 * 1710 - 3 - 0.182 * 4.5 / 43)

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

    def asint(x, k=12):
        return np.rint(10**k * np.array(x)).astype(np.int64).tolist()

    matrices = []
    for l, M in enumerate(mats):
        f = sig * (2.5 / Q) ** (l * 0.5)
        if l == 0:
            f = np.r_[1.0, f]
        matrices.append(asint(M.value * np.outer(f, f) + 2.0e-7 * np.eye(len(f)) * (l == 0)))
    if pr:
        print(
            R,
            W,
            high,
            mode,
            rank,
            "cost",
            float(ep.value),
            "theta",
            theta.value.round(3),
            "H",
            H.value.round(4),
            "max error",
            np.max(off.value + (bal.value[i] + bal.value[j] + bal.value[k]) / 3),
            np.max(diag.value - (R - 2) * bal.value),
            flush=True,
        )
    if ep.value > -1.2 and R != W:
        return None
    if ep.value > -0.3:
        raise ValueError(R, W, ep.value)
    return dict(
        range=[R, W, high, mode, rank],
        h=asint(H.value),
        a=asint(lam.value + np.r_[0.001 if R >= 2306 else 0.00002, np.zeros(7)]),
        theta=asint(theta.value),
        balance=asint(bal.value),
        M=matrices,
    )


def single(q):
    W = q[1]
    rank = 8 if W <= 1068 else 10 if W <= 2305 else 12 if W <= 3048 else 16
    return assemble(*q, rank=rank, mode=4, edge=0.000005 if W == 4320 else 0.000002)


from concurrent.futures import ProcessPoolExecutor

batch = [
    (76, 405, 0),
    (406, 480, 0),
    (481, 556, 0),
    (557, 660, 0),
    (661, 818, 0),
    (819, 1068, 0),
    (1069, 1600, 0),
    (76, 1068, 1),
    (1069, 1600, 1),
    (1601, 2305, 1),
    (2306, 3048, 1),
    (3049, 4320, 1),
]


def search(tasks, p):
    rows = []
    while tasks:
        next_tasks = []
        for (u, v, h), row in zip(tasks, p.map(single, tasks)):
            if row:
                rows.append(row)
            else:
                assert v > u
                m = (u + v) // 2
                next_tasks.extend([(u, m, h), (m + 1, v, h)])
        tasks = next_tasks
    rows.sort(key=lambda q: q["range"])
    return rows


if __name__ == "__main__":
    with ProcessPoolExecutor(7) as p:
        rows = search(batch, p)
    print("Combined", len(rows), "rows")
    Path("kernels.json").write_text(json.dumps(rows) + "\n")
