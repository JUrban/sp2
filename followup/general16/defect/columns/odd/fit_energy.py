"""Search for inequalities for the finite contact alphabet. No part of verification."""

import sys, json
import numpy as np
from itertools import combinations_with_replacement
from pathlib import Path
import cvxpy as cp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fit_binary import terms, gang, marks, average


def assemble(R, W, high, D=5, mode=2, rank=8, edge=2.0e-6, pr=True):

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
    cons.append(total <= 0.7365)
    V = (T * T - 1) * (T * T - 4) * (0.25 - T * T / 20 + 11 * T / 80)
    M2 = (6 * np.array(terms(T))[1] + 0.62 * np.array(terms(T))[2]) / 4320 - 0.0001708 * V
    diag = diag + 100 * np.where(
        T > 1,
        np.array([0, 0, 0, 0, 16731, 0, -92319, -258290, -390345], float)[:d] * 1.0e-6 + M2,
        0,
    )
    S = 12500.0
    Padd = 100 * (0.404 + 0.68 + 0.144 + 0.0001708 * 1710 - 3 - 0.62 * 4.5 / 43)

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
    rank = 8 if W <= 818 else 10 if W <= 2305 else 12 if W <= 3048 else 14 if W <= 3420 else 16
    return assemble(*q, rank=rank, mode=2, edge=0.000005 if W == 4320 else 0.000002)


from concurrent.futures import ProcessPoolExecutor

batch = [
    (
        0,
        80,
        [425, 441, 453, 463, 471, 479, 487, 495, 503, 512, 522, 535, 550, 570, 595, 635, 690, 818],
    ),
    (0, 819, [832, 852, 893, 973, 1100, 1370, 1600]),
    (1, 80, [818, 1300, 1600, 2305, 3048, 4320]),
]


def run(tasks):
    with ProcessPoolExecutor(8) as p:
        return list(p.map(single, tasks))


if __name__ == "__main__":
    tasks = [(u, v, h) for h, k, r in batch for u, v in zip([k] + [q + 1 for q in r], r)]
    rows = run(tasks)
    assert all(rows)
    Path("energy.json").write_text(json.dumps(rows) + "\n")
