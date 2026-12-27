"""Sampled search for squared cutoff 14. The checkers handle the continuous domain."""

import numpy as np
from math import comb, sqrt
from scipy.optimize import linprog
from numpy.polynomial import Polynomial as pol
from scipy.special import roots_jacobi
import warnings, json

warnings.filterwarnings("ignore")


def crit(
    D=sqrt(14),
    a=0.97,
    n=100,
    nu=60,
    m=7,
    alpha=5.44,
    b=7.5,
    minslack=0.00001,
    spike=0.001,
    pair=False,
    mode=1,
    ret=False,
):
    u = np.unique(
        np.r_[np.linspace(0, 1 / D, nu + 1), np.linspace(1 / sqrt(18), 1 / D, nu + 1), 1 / 4]
    )[:, None]
    d = 1 / np.maximum(u, 1.0e-10)
    z = np.unique(
        np.r_[
            np.linspace(-2, 2, 2 * n + 1),
            np.linspace(-1.1, -0.28, n + 1),
            -a,
            -np.linspace(a, a + 0.12, n // 4 + 1),
        ]
    )
    k = np.array([4.0, 6.0, 8.0, 10.0, 12.0])
    z = np.c_[
        np.broadcast_to(z[None, :], (len(u), len(z))),
        (d * d - 10) / (2 * d),
        -(d * d + 4 - k) / (2 * d),
        (10 - d * d) / (2 * d),
        (8 - d * d) / (2 * d),
        (D * D - 16 - d * d) / (4 * d),
    ]
    u = np.broadcast_to(u, z.shape)
    d = np.broadcast_to(d, z.shape)
    fwd = d * d + 4 + 2 * z * d
    ok = (
        (z >= -2)
        & (z <= 2)
        & (
            (fwd >= 14 - 1.0e-7)
            | ((fwd >= 4 - 1.0e-7) & (abs(fwd - 2 * np.rint(fwd / 2)) < 1.0e-7))
        )
    )
    u = u[ok]
    z = z[ok]
    d = d[ok]
    mid = d * d + 4 + 2 * z * d

    def V(t):
        return np.stack([np.maximum(t - a, 0.0) ** i for i in range(1, m + 1)], axis=-1)

    def f(j):
        s = np.sqrt(np.maximum(1e-10, 1 + 2 * j * z * u + 4 * j * j * u * u))
        dv = (2 * j * z + 4 * j * j * u) / (s + 1)
        w = (z + 4 * j * u) / s
        ok = (w >= a) & (s >= D * u - 1.0e-10)
        if j == 2:
            ok = ok & ((mid >= 14 - 1.0e-7) | (abs(mid - 12) < 1.0e-7))
        C = np.where(ok, s**-b * np.exp(-alpha * dv), 0.0)
        return V(np.minimum(w, 2.0)) * C[:, None]

    F = sum(f(j) for j in [1, 2])
    # Here z is the negative of the outgoing projection, so use -z in W and P.
    X = np.stack([(-z) ** j for j in range(8)]).T
    mu = np.array([1.0, 0.0, 0.25, 0.0, 1 / 6, 0.0, 1 / 6, 0.0])
    G = np.c_[X, F - V(-z)]
    R = -(minslack + spike * np.sum(F, axis=1))
    # Keep largest constraints on first solve
    h, t = roots_jacobi(1024, 6.5, 6.5)
    we = V(h * 2).T @ t / t.sum()
    A = np.c_[np.zeros((m, 8)), -np.eye(m)]
    B = np.zeros(m)
    if mode == 2:
        A, B = A[:2], B[:2]
    choices = np.random.default_rng(591).choice(len(z), 1000, replace=False)
    choices = np.unique(np.r_[choices, np.where(abs(mid - 12) < 1.0e-7)[0][::20]])
    for j in range(100):
        A = np.vstack([A, G[choices]])
        B = np.r_[B, R[choices]]
        sol = linprog(
            np.r_[0 * mu, we],
            A_ub=A,
            b_ub=B,
            A_eq=np.r_[mu, np.zeros_like(we)][None, :],
            b_eq=[1.0],
            bounds=(None, None),
            options={
                "threads": 1,
                "primal_feasibility_tolerance": 1e-8,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        if not sol.success:
            if j == 0:
                choices = np.random.default_rng(999).choice(len(z), 4000, replace=False)
                continue
            print(D, sol.message)
            return
        val = G @ sol.x - R
        if val.max() < 1.0e-7:
            break
        best = np.argpartition(val, -80)[-80:]
        choices = best[val[best] > 1.0e-7]
    p = sol.x[: len(mu)]
    w = sol.x[len(mu) :]
    print(
        "D",
        round(D, 3),
        "a",
        a,
        "cost",
        round(sol.fun, 4),
        np.round(p, 5),
        np.round(w, 4),
        flush=True,
    )
    return p, w


def gegen(t, d):
    M = [t * 0 + 1, t]
    for i in range(1, d):
        M.append(((2 * i + 14) * t * M[i] - i * M[i - 1]) / (i + 14))
    return np.stack(M, axis=-1)


def cap(a, w, d=12, n=400, q=15, gap=0.0003, kind=1, cl=0.935):
    z = np.linspace(-2, 2, n + 1)
    g = gegen(z / 2, d)[:, None, :] * gegen(np.linspace(cl, 1, q), d)[None, :, :]
    T = np.repeat(pol([0] + list(w))(np.maximum(z - a, 0.0)), q)
    scale = np.array(
        [sqrt(comb(15 + i, 15) - (comb(13 + i, 15) if i >= 2 else 0)) for i in range(d + 1)]
    )
    A = -g.reshape(-1, d + 1) * scale
    B = -T - gap
    choices = np.arange(0, len(A), q * 6)
    xx = np.zeros((0, d + 1))
    yy = np.zeros(0)
    for it in range(80):
        xx = np.vstack([xx, A[choices]])
        yy = np.r_[yy, B[choices]]
        res = linprog(
            np.eye(d + 1)[0],
            A_ub=xx,
            b_ub=yy,
            bounds=(None, None),
            options={
                "threads": 1,
                "primal_feasibility_tolerance": 1e-8,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        if not res.success:
            print(res.message)
            return
        val = A @ res.x - B
        if val.max() < 1.0e-7:
            break
        v = val.reshape(-1, q)
        ch = v.argmax(axis=1) + np.arange(len(v)) * q
        choices = ch[val[ch] > 1.0e-7]
    T = res.x * scale
    print(
        "a", a, "d", d, "mean", round(res.fun, 4), np.round(T, 5) if kind == 1 else "", flush=True
    )
    return T


def reconstruct():
    a = 0.94
    raw, weights = crit(a=a, n=180, nu=72)
    p = np.rint(raw * 100000).astype(int).tolist()
    p[0] -= 2000
    w = [0] + np.rint(weights * 10000).astype(int).tolist()
    t = cap(a, np.array(w[1:]) / 10000, 10, n=2000, gap=0.02, cl=0.925)
    T = np.rint(t * 100000).astype(int).tolist()
    T[0] = 696000
    return {"a_1000": 940, "P_100000": p, "W_10000": w, "T_100000": T}


if __name__ == "__main__":
    print(json.dumps(reconstruct()))
