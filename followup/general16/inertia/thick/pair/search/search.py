"""Numerical search on a grid. No proof step uses this search."""

import math

import numpy as np
from scipy.linalg import svd
from scipy.optimize import linprog
from scipy.special import jv, roots_jacobi
from shells import Q

a = 2.0
b = 9.5**0.5
v0 = np.pi**8 / math.factorial(8)
Va = v0 * a**16
Vb = v0 * b**16
c = 2 * np.pi * a * b
rho = 0.09484


def K(x, y):
    z = c * np.outer(x, y)
    return jv(7, z) * math.factorial(7) * (2 / z) ** 7


def nodes(n=40):
    x, w = roots_jacobi(n, 0, 7)
    return np.sqrt((1 + x) / 2), w / 32


def trial(n=34, step=0.01, limit=1.6, check=0.0025, outer=2.5, save=None):
    # extra discrete physical shells and frequency shells
    x, w = nodes(n)
    u = Va**0.5 * w**0.5
    v = Vb**0.5 * w**0.5
    M = K(x, x) * np.outer(u, v)
    za = np.arange(1, limit + 0.00001, step)
    zb = np.arange(1 + step, limit + 0.00001, step)
    e = np.arange(1, outer, check)
    m = np.array(
        [
            4415.0,
            2968,
            118086,
            28625,
            456293,
            59144,
            653014,
            3523794,
            12553746,
            8433270,
            38679385,
            41748009,
        ]
    )
    # normalize all equations by dividing physical equation by rho
    m_scale = m * np.array([3 / 4415, 3 / 2968] + [0.0099] * 10)
    A0 = 2e4 * za**10
    B0 = 1.0e7 * zb**10
    t = np.r_[Q**0.5 / b, zb]
    sc = rho * np.r_[m_scale, B0]
    m0 = rho * np.r_[m, np.zeros(len(zb))]
    D = np.block(
        [
            [np.eye(n), M, np.zeros((n, len(za))), K(x, t) * np.outer(u, sc)],
            [M, np.eye(n), K(x, za) * np.outer(v, A0), np.zeros((n, len(t)))],
        ]
    )
    j = np.r_[-u * (rho + K(x, t) @ m0), -v]
    T = np.block(
        [
            [
                np.zeros((len(e), n)),
                K(e, x) * v / rho,
                np.zeros((len(e), len(za))),
                K(e, t) * sc / rho,
            ],
            [K(e, x) * u, np.zeros((len(e), n)), K(e, za) * A0, np.zeros((len(e), len(t)))],
        ]
    )
    shift = np.r_[1 + K(e, t) @ m0 / rho, np.ones(len(e))]
    norms = np.r_[1e4 * np.ones(2 * n), np.ones(len(A0) + len(sc))]
    D *= norms
    T *= norms
    U, s, V = svd(D, full_matrices=False)
    print("cond", s[0] / s[-1], len(x), len(za), len(zb))
    h = U.T @ j / s
    g = T @ V.T
    shift = shift + g @ h
    T = T - g @ V
    bd = [(-1500, 1500)] * (2 * n) + [(0, 20)] * len(za) + [(-1, 1)] * len(m) + [(0, 20)] * len(zb)
    bd[2 * n] = (0.0, 6800.0 / 2e4)
    sol = linprog(
        np.r_[np.zeros(len(bd)), -1],
        A_eq=np.c_[V, np.zeros(len(V))],
        b_eq=h,
        A_ub=np.c_[-T, np.ones(len(shift))],
        b_ub=shift,
        bounds=bd + [(-1e6, 1)],
        method="highs-ipm",
        options={"primal_feasibility_tolerance": 1e-8},
    )
    if sol.success:
        print(
            n,
            step,
            limit,
            check,
            "slack",
            -sol.fun,
            "eq",
            np.max(abs(V @ sol.x[:-1] - h)),
            "bounds",
            np.max(np.abs(sol.x[: 2 * n])),
        )
        a0 = sol.x[2 * n : 2 * n + len(za)] * A0
        b0 = m0 + sc * sol.x[2 * n + len(za) : -1]
        hi, ki = np.split(sol.x[: 2 * n] * 10000, 2)
        if save:
            np.savez(save, za=za, t=t, A=a0, B=b0, x=x, w=w, u=hi, v=ki)
        return sol
    print(sol.message)


if __name__ == "__main__":
    trial(n=75, step=0.005, limit=2.6, check=0.004, outer=3.75, save="trial")
