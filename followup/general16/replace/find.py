"""Rebuild the trial functions for the finite saturation calculation, using SciPy."""

from math import ceil
import numpy as np
from scipy.special import hyp0f1
from scipy.optimize import linprog


def omega(z, w):
    return hyp0f1(8, -np.asarray(z)[:, None] * w[None, :] ** 2 / 4)


def grid(step=0.04):
    return np.r_[
        np.arange(4, 8, step),
        np.arange(8, 16, 0.12),
        np.arange(16, 30, 0.25),
        np.arange(30, 60, 0.5),
        np.arange(60, 106, 1),
        np.arange(106, 202, 2),
        np.arange(202, 301, 3),
    ]


def solve(
    M=5000,
    N=28,
    want=840,
    wlo=2.3,
    whi=10,
    step=0.075,
    quiet=False,
):
    z = grid()
    h = np.arange(4, 302, 2)
    w = np.round(np.arange(wlo, whi, step), 6)
    f = omega(z, w)
    H = omega(h, w)
    G = omega([2, 0, 4], w)
    Cr = np.array([N * G[0], G[1] + want * G[2]])

    nc = len(Cr)

    I = np.arange(len(w))
    # start f,h,((1,1)), extra if needed
    idx = np.repeat(I, 4)
    t = np.tile([0, np.pi / 2, np.pi / 4, -np.pi / 4], len(w))

    def select(ix, t):
        a, b = np.cos(t), np.sin(t)
        U = f[:, ix] * a**2
        V = f[:, ix] * (a * b)
        W = H[:, ix] * b**2
        S = Cr[:, ix] * (a * b)
        return np.r_[U, W, -V, -S]

    S = select(idx, t)
    R = np.zeros((len(S), 3))
    R[: len(z), 0] = -1 / M
    R[len(z) : len(z) + len(h), 1] = -1 / M
    R[len(z) + len(h) : -nc, 2] = -1 / M
    sv = np.r_[np.full(len(z) * 2 + len(h), 1e4), np.ones(nc)]
    C = np.r_[np.zeros(len(R) - nc), -np.ones(nc)]
    for i in range(24):
        res = linprog(
            np.r_[np.ones(len(t) + 2) / 2, 1.0],
            A_ub=np.c_[S, R] * sv[:, None],
            b_ub=C * sv,
            options=dict(
                dual_feasibility_tolerance=1e-8, primal_feasibility_tolerance=1e-8, threads=1
            ),
        )
        if not res.success:
            print(res.message)
            return
        B = -res.ineqlin.marginals * sv
        J, K, L, O = np.split(B, [len(z), len(z) + len(h), len(z) * 2 + len(h)])
        X = 0.5 + J @ f
        Y = 0.5 + K @ H
        Z = -(L @ f + O @ Cr) / 2
        v = (X + Y) / 2 - np.hypot((X - Y) / 2, Z)
        angle = (np.arctan2(-2 * Z, Y - X)) / 2
        if not quiet:
            print(M, N, i, res.fun, len(t), v.min(), O[:3].round(5), flush=True)
        if min(v) > -2.0e-6 or i == 23:
            break
        j = np.flatnonzero(v < -2.0e-6)
        idx = np.r_[idx, j]
        t = np.r_[t, angle[j]]
        S = np.c_[S, select(j, angle[j])]
    u = idx[res.x[:-3] > 1e-9]
    t = t[res.x[:-3] > 1e-9]
    r = res.x[:-3][res.x[:-3] > 1e-9]
    # recover weights
    U = np.bincount(u, r * np.cos(t) ** 2, minlength=len(w))
    V = np.bincount(u, r * np.cos(t) * np.sin(t), minlength=len(w))
    W = np.bincount(u, r * np.sin(t) ** 2, minlength=len(w))
    iw = np.unique(u)
    pkg = dict(freq=w[iw], u=U[iw], v=V[iw], w=W[iw], ep=res.x[-3:] / M)
    if not quiet:
        print("sol", np.array([w, U, V, W])[:, iw].T.round(8), flush=True)
        print(
            "objective",
            res.fun,
            "allow",
            res.x[-3:] / M,
            "components",
            sum(U),
            sum(W),
            res.x[-3:],
            flush=True,
        )
        print("g", (omega(np.arange(0, 8.05, 0.25), w) @ V).round(6), flush=True)

    return res.fun, pkg


def print_data(q):
    r = np.linspace(0, 4, 501)
    g = omega(4 - r, q["freq"]) @ q["v"]
    X = r[:, None] ** np.arange(8)[None, :] / g[:, None]
    res = linprog(
        np.r_[np.zeros(8), -1],
        A_ub=np.r_[np.c_[X, np.zeros(len(X))], np.c_[-X, np.ones(len(X))]],
        b_ub=np.r_[np.ones(len(X)), np.zeros(len(X))],
    )
    assert res.success
    print(*list((res.x[:-1] * 0.9999 * 1.0e9).astype("int64")))
    for f, u, v, w in zip(q["freq"], q["u"], q["v"], q["w"]):
        print(int(round(f * 40)), ceil(u * 10**10) + 3, int(v * 10**10), ceil(w * 10**10) + 3)


if __name__ == "__main__":
    _, pkg = solve(quiet=True)
    print_data(pkg)
