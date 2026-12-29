"""Search for inequalities for the finite contact alphabet. No part of verification."""

import sys, os, json
import numpy as np
from itertools import combinations_with_replacement
from pathlib import Path
import cvxpy as cp

home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parents[1] / "cone"))
from fit import terms, gang, poly

marks = np.array(
    [
        [4080, 7880000, 710000, 90500, 3400, 10],
        [8700, 3750000, 234000, 29600, 1130, 10],
        [3120, 10000000, 1060000, 139000, 5300, 10],
        [6170, 5350000, 380000, 48000, 1800, 10],
    ],
    dtype=float,
)
mval = marks[:, 1:] * 1.0e-9


def average(t, u, v):
    # symmetrized with all three corners fixed
    both = (t == 1.5) & (u == 1.5)
    mixed = ((t == 1.5) & ((u == 2.5) | (u == 3.5))) | ((u == 1.5) & ((t == 2.5) | (t == 3.5)))
    ix = np.clip(np.rint(v + 2).astype(int), 0, 3)
    return both[:, None] * mval[:, ix].T + mixed[:, None] * mval[:, 4]


def assemble(R, W, high, D=5, mode=3, rank=8, edge=2.0e-6, pr=True):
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
    if mode == 3:
        cons.append(total == 1)
    else:
        cons.append(total <= 0.796)
        mix = cp.Variable(nonneg=True)
        cons.append(mix <= 1)
        if mode in [0, 1]:
            cons.append(mix == mode)
        for a, b in enumerate([1 - mix, mix]):
            V = (T * T - 1) * (T * T - 4) * (0.25 - T * T / 20 + 11 * T / 80)
            p = np.where(
                T > 1,
                np.polynomial.polynomial.polyval(-T, poly(a)) - (0.0002135 - 0.0000386) * V,
                0,
            )
            diag = diag + b * 100 * p
            S = S + 100 * b * [625, 33.65][a]
            Padd = Padd + 100 * b * (
                [1.087, 2.60][a] + 1.189 + 0.18 + 0.0002135 * 1710 - 3 - 0.62 * 4.5 / 43
            )
    cons.extend(diag - (r - 2) * bal <= -edge for r in (R, W))
    cost0 = Y[0, 0] + cp.sum(lam[1:]) - np.array([631.8, 2160, 19440 / 43]) @ H + Padd
    B = S - Dc * H[1] + rank * marks[:, 0] @ theta
    cons.extend(ep >= cost0 + (r - 1) * lam[0] + B / r for r in (R, W))
    prob = cp.Problem(cp.Minimize(ep + 1.0e-9 * sum(cp.trace(K) for K in mats)), cons)
    try:
        out = prob.solve(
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
        a=asint(lam.value + np.r_[0.0002 if R >= 2576 else 0.00002, np.zeros(7)]),
        theta=asint(theta.value),
        balance=asint(bal.value),
        M=matrices,
        mix=asint(mix.value) if mode != 3 else None,
    )


def batches():
    for high, rank, start, ends in [
        (
            0,
            8,
            1,
            [
                440,
                450,
                457,
                462,
                466,
                470,
                474,
                478,
                481,
                484,
                487,
                490,
                493,
                496,
                499,
                503,
                507,
                511,
                515,
                520,
                525,
                530,
                536,
                544,
                553,
                565,
                580,
                600,
                625,
                660,
                720,
                860,
                1088,
            ],
        ),
        (1, 8, 1, [1088]),
        (0, 10, 1089, [1500]),
        (1, 10, 1089, [1500, 2575]),
        (1, 16, 2576, [4320]),
    ]:
        for v in ends:
            yield start, v, high, 3, rank
            start = v + 1


def single(q):
    R, W, high, mode, rank = q
    return assemble(R, W, high, mode=mode, rank=rank)


if __name__ == "__main__" and sys.argv[1:] == ["--tables"]:
    from concurrent.futures import ProcessPoolExecutor

    with ProcessPoolExecutor(max_workers=8) as pool:
        rows = list(pool.map(single, batches()))
    Path("projections.json").write_text(json.dumps(rows) + "\n")
elif __name__ == "__main__":
    R, W, high, mode, rank = map(int, sys.argv[1:6])
    dd = assemble(R, W, high, mode=mode, rank=rank)
    if dd and os.getenv("FILE"):
        Path(os.environ["FILE"]).write_text(json.dumps(dd) + "\n")
