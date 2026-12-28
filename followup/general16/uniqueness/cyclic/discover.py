"""Numerical discovery for the symmetric three-point obstruction. No proofs.

Requires NumPy, SciPy, CVXPY and Clarabel. Run from a scratch directory,
then verify the proposed data in a copy of the certificate directory.
"""

from itertools import combinations_with_replacement
from math import factorial, gamma, pi
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog
from scipy.special import beta, betainc, eval_gegenbauer, jv


def omega(d, x):
    return gamma(d / 2) * (x / 2) ** (1 - d / 2) * jv(d / 2 - 1, x)


V = pi**8 / factorial(8)
S = 16 * V
rho = 0.06251


def design(R=3.2, step=0.04, h=0.024, kmax=27, cap=1, pr=1, hi=2.0):
    r = np.linspace(2, R, round((R - 2) / step) + 1)
    k = np.arange(0.0, kmax, h)
    k[0] = 1e-5
    scale = 8200 * (r / 2) ** 12
    a = np.c_[-omega(16, k[:, None] * r) * scale, np.ones(len(k))]
    b = 1 - rho * V * R**16 * omega(18, k * R)
    if hi > 0:
        a = np.vstack([a, np.c_[-a[:, :-1], np.ones(len(k))]])
        b = np.r_[b, hi - b]
    scale2 = np.maximum(abs(a).max(1) / 1e5, 1)
    res = linprog(
        np.r_[np.zeros(len(r)), -1],
        A_ub=a / scale2[:, None],
        b_ub=b / scale2,
        bounds=[(0, cap)] * len(r) + [(None, None)],
        method="highs-ipm",
        options={"primal_feasibility_tolerance": 1e-8, "dual_feasibility_tolerance": 1e-9},
    )
    if not res.success:
        print(res.message)
        return
    m = res.x[:-1] * scale
    use = m > 1e-6
    m = m[use]
    r = r[use]
    if pr:
        print("R", R, "slack", round(-res.fun, 6), "terms", len(m), "cap", cap, flush=True)
        for u, w in zip(r, m):
            print(
                f"{u:6.3f} {w:12.1f} {w / (8200 * (u / 2) ** 15):8.4f} {w / (rho * S * u**15):8.4f}",
                flush=True,
            )
    return r, m, R


def G(k, r, m, R):
    return 1 - omega(18, k * R) * (rho * V * R**16) + omega(16, k[:, None] * r) @ m


def zp(t, l, d=16):
    return eval_gegenbauer(l, d / 2 - 1, t) / eval_gegenbauer(l, d / 2 - 1, 1.0)


def angularK(d, ra, rb, L, pr=False, allQ=False):
    r, m, R = d
    C = 1 / beta(0.5, 7.5)
    inv = 1 / (2 * np.outer(ra, rb))
    f = np.add.outer(ra**2, rb**2)
    v = np.clip((f - R**2) * inv, -1.0, 1.0)
    t = np.clip((f[..., None] - r[None, None, :] ** 2) * inv[..., None], -1.0, 1.0)
    D = (1 - t**2) ** 6.5 * (C * inv[..., None] * (2 * m / (rho * S * r**14)))
    out = []
    Q = []
    p0 = np.ones_like(t)
    p1 = t.copy()
    for l in range(L + 1):
        cap = (
            betainc(7.5, 7.5, (1 - v) / 2)
            if l == 0
            else C / 15 * (1.0 - v**2) ** 7.5 * zp(v, l - 1, d=18)
        )
        B = np.sum(D * p0, axis=2) - cap
        if pr:
            print(l, B[0, 0], cap[0, 0], flush=True)
        if allQ:
            Q.append(D * p0)
        out.append(B)
        p0, p1 = p1, ((2 * l + 16) * t * p1 - (l + 1) * p0) / (l + 15)
    return (np.array(out), np.array(Q)) if allQ else np.array(out)


def moments(d, L=45, end=0, n=120):
    r, m, R = d
    if end:
        x, h = np.polynomial.legendre.leggauss(n)
        x = R + (end - R) / 2 * (x + 1)
        h *= rho * S * x**15 * (end - R) / 2
        a = np.r_[r, x]
        u = np.sqrt(np.r_[m, h])
    else:
        a = r
        u = np.sqrt(m)
    H = angularK(d, a, a, L) * np.outer(u, u)
    return H + np.eye(len(a))


def shifted(d, L, end=10, n=90, shift=0.04):
    r, _m, _R = d
    A = moments(d, L, end=end, n=n)
    A -= shift * np.eye(len(A[0]))
    t = len(r)
    D = A[:, t:, :t]
    return D.transpose(0, 2, 1) @ np.linalg.solve(A[:, t:, t:], D) + shift * np.eye(t)


def solve(d, L=14):
    # Shift the full sampled operator by 0.04 before the Schur complement.
    r, m, R = d
    t = len(r)
    Lmax = L + 5
    gap = min(G(np.arange(1e-5, 40, 0.0025), r, m, R))
    H, Q = angularK(d, r, r, Lmax, False, True)
    H = H * np.sqrt(np.outer(m, m)) + np.eye(t)
    Q = Q * np.sqrt(np.outer(m, m))[..., None]
    D = shifted(d, Lmax) * gap
    B = H - D * (1 / gap)
    print(
        "sampled Fourier gap",
        gap,
        "lowest Schur eigenvalue before corrections",
        np.linalg.eigvalsh(B).min(),
    )
    C = list(combinations_with_replacement(range(t), 3))
    keys = {c: i for i, c in enumerate(C)}
    index = np.zeros((t, t, t), int)
    for i, j, k in np.ndindex(index.shape):
        index[i, j, k] = keys[tuple(sorted([i, j, k]))]
    # scale variables so biggest correction to B_j is about 1
    amp = np.full(len(C), 1.0)
    np.maximum.at(amp, index.ravel(), Q[0].ravel())
    v = cp.Variable(len(C))
    u = cp.Variable()
    lim = np.minimum(amp, 25)
    c = [v >= -lim, v <= lim]
    F = v[index.ravel()]
    for l in range(L + 1):
        U = cp.sum(
            cp.reshape(cp.multiply((Q[l] / amp[index]).ravel(), F), (t * t, t), order="C"), axis=1
        )
        c.append(B[l] + cp.reshape(U, (t, t), order="C") >> u * np.eye(t))
    prob = cp.Problem(cp.Maximize(u), c)
    try:
        prob.solve(solver="CLARABEL", verbose=False)
    except cp.error.SolverError as e:
        print(e)
        return
    if v.value is None:
        print(prob.status)
        return
    w = (v.value / amp)[index]
    C2 = B + np.sum(Q * w, axis=3)
    eig = np.linalg.eigvalsh(C2)
    print(
        "slack",
        round(float(u.value), 6),
        "post",
        round(eig[: L + 1].min(), 5),
        "tail",
        round(eig[L + 1 :].min(), 6),
        "min",
        int(eig.argmin() // t),
        "largest correction",
        round(abs(w).max(), 4),
        flush=True,
    )

    return w


if __name__ == "__main__":
    d = design()
    w = solve(d)
    r, m, R = d
    if len(r) != 7 or w is None:
        raise RuntimeError("The search chose a different candidate")
    with Path("data.txt").open("x") as f:
        print(242861210531, file=f)
        print(*[round(t * 25) for t in r], file=f)
        print(*[round(v * 0.0645 / rho * 10**6) for v in m], file=f)
        for i in range(len(r)):
            for j in range(i, len(r)):
                print(*[round(w[i, j, k] * 10**10) for k in range(j, len(r))], file=f)
