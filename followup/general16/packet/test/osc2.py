from scipy.optimize import linprog
from scipy.special import eval_gegenbauer as Z
import numpy as np


def env(b=0.74, h=30, k=41, want=7300, dx=0.001, mode=0, pr=0):
    x = np.arange(0, 1.00000001, dx)
    y = np.arange(-1, 0.5000001, dx)
    i = np.arange(0, h + 1, 2)
    j = np.arange(k + 1)
    H = Z(i[:, None], 7, x).T / Z(i, 7, 1)
    K = Z(j[:, None], 7, y).T / Z(j, 7, 1)
    # optimize D with allowance f0
    cav = np.ones(len(j))
    A = np.eye(len(i))
    mix = np.eye(len(j))[i]
    C = np.block([[-H, np.zeros((len(x), len(j)))], [np.zeros((len(y), len(i))), K], [A, -mix]])
    if mode:
        C = np.vstack([C, np.hstack([-A, -mix])])
    d = np.r_[-np.cos(8 * np.pi * b * x), np.zeros(len(C) - len(x))]
    aux = np.zeros(len(d))
    aux[len(x) : len(x) + len(y)] = -1
    r = linprog(
        np.r_[np.zeros(len(i)), cav, want - 1],
        A_ub=np.c_[C, aux],
        b_ub=d,
        bounds=[(None, None)] * len(i) + [(0, None)] * len(j) + [(None, None)],
    )
    print("b", b, "mode", mode, "D", r.fun, flush=True)
    if pr:
        print("h", r.x[: len(i)].round(3))
        print("k", r.x[len(i) :].round(3))
        u = -r.ineqlin.marginals[: len(x)]
        v = -r.ineqlin.marginals[len(x) : len(x) + len(y)]
        print(
            "umass",
            u.sum(),
            list(zip(x[u > 0.01].round(3).tolist(), u[u > 0.01].round(1).tolist())),
        )
        print(
            "vmass",
            v.sum(),
            list(zip(y[v > 0.01].round(3).tolist(), v[v > 0.01].round(1).tolist())),
        )
    return r


if __name__ == "__main__":
    env(pr=1)
    for b in [0.5, 0.55, 0.6, 0.65, 0.7, 0.74, 0.755, 0.8, 0.85, 0.9, 1.0]:
        env(b, mode=0)
        env(b, mode=1)
