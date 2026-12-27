import numpy as np
from math import *
from scipy.optimize import linprog
from numpy.polynomial import Polynomial as pol
from scipy.special import roots_jacobi
import scipy.sparse as sp, warnings

warnings.filterwarnings("ignore")


def crit(
    D=4,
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
    u = np.linspace(0, 1 / D, nu + 1)[None, :]
    z = np.unique(
        np.r_[
            np.linspace(-2, 2, 2 * n + 1),
            np.linspace(-1.075, -0.29, n + 1),
            -np.linspace(4 / D, 4 / D + 0.025, n // 4 + 1),
            a,
            np.linspace(a, a + 0.12, n // 4 + 1),
        ]
    )
    us = np.broadcast_to(u, (len(z), len(u[0])))
    # Boundary values for j=2 and j=1 parent radius D.
    par = np.array(
        [
            (z + np.sqrt(np.maximum(0, z * z + D**2 / j**2 - 4))) / (D**2 - 4 * j**2) * j
            if D > 2 * j
            else np.where(z < 0, -1 / (2 * z * j), 1.0)
            for j in [1, 2]
        ]
    )
    us = np.c_[us, par.T.clip(0, 1 / D)]
    z = np.broadcast_to(z[:, None], us.shape).ravel()
    u = us.ravel()

    def V(t):
        return np.stack([np.maximum(t - a, 0.0) ** i for i in range(1, m + 1)], axis=-1)

    def f(j):
        s = np.sqrt(np.maximum(1e-10, 1 + 2 * j * z * u + 4 * j * j * u * u))
        dv = (2 * j * z + 4 * j * j * u) / (s + 1)
        w = (z + 4 * j * u) / s
        ok = (w >= a) & (s >= D * u - 1.0e-10)
        C = np.where(ok, s**-b * np.exp(-alpha * dv), 0.0)
        return V(np.minimum(w, 2.0)) * C[:, None]

    F = sum(f(j) for j in [1, 2])
    X = np.stack([z**j for j in range(8)]).T
    mu = np.array([1.0, 0.0, 0.25, 0.0, 1 / 6, 0.0, 1 / 6, 0.0])
    G = np.c_[X, F - V(z)]
    R = -(minslack + spike * np.sum(F, axis=1))
    # Keep largest constraints on first solve
    h, t = roots_jacobi(1024, 6.5, 6.5)
    we = V(h * 2).T @ t / t.sum()
    A = np.c_[np.zeros((m, 8)), -np.eye(m)]
    B = np.zeros(m)
    if mode == 2:
        A, B = A[:2], B[:2]
    choices = np.arange(0, len(z), max(3, nu))
    choices = np.unique(np.r_[choices, np.arange(0, len(z), 2 * us.shape[1]) + nu])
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
            print(D, sol.message)
            return
        val = G @ sol.x - R
        if val.max() < 1.0e-7:
            break
        ar = val.reshape(us.shape)
        choices = ar.argmax(axis=1) + np.arange(ar.shape[0]) * ar.shape[1]
        choices = choices[val[choices] > 1.0e-7]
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


if __name__ == "__main__":
    for r in [0.94, 0.95, 0.955, 0.96, 0.965, 0.97, 0.972, 0.975, 0.98, 0.99, 1.0, 1.005, 1.01]:
        crit(a=r, n=240, nu=72)
