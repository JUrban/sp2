"""Continuous tests for sharp polynomial candidates with a prescribed zero set."""

from allface import setup
from general import character
from search import Polynomial, worst
from scipy.optimize import linprog
import numpy as np
import sys, os


def forms(C, R, row, x):
    X = np.array(x).reshape(-1, 8)
    u = 2 * X**2 - 1
    L, q, B, I, _ = character(2 * u, R)
    assert C == B
    V = L[: len(X)].copy()
    mask = np.prod(X, axis=1) < 0
    V[np.ix_(mask, [d[0] % 2 == 1 for d in C])] *= -1
    z = (u * u).sum(axis=1)
    g = np.minimum(z, 2 - z * 0.25).reshape(-1, 2).sum(axis=1)
    return row(V[::2], V[1::2]), g


def run(R, src, wd, steps=35, num=225, level=4, taper=1.0):
    C, q, a, b, row, E, F, A, bounds, labs = setup(R, level)
    N = len(a)
    penalties = np.ones(len(A))
    E = np.column_stack([E, np.zeros(len(E))])
    A = np.column_stack([-A, penalties])
    bounds.append((None, 1.0))
    M = np.load(src)["M"]
    x0 = []
    extra = []
    it = 0
    z = 1.0
    none = 0
    while it < steps:
        p = Polynomial(C, M)
        k = num if not none else 2000 if none == 1 else 6000
        testpenalty = max(0, z * 0.94 * taper) if it else 0
        init = x0[-120:]
        new = worst(p, init, k, seed=200 + it, penalty=testpenalty)
        if not new:
            if none == 2:
                break
            none += 1
        else:
            none = 0
        print("cuts", it, len(new), new[0][0] if new else None, flush=True)
        it += 1
        if new:
            X = [x for f, x in new]
            V, g = forms(C, R, row, X)
            assert (
                np.max(
                    abs(
                        V @ (2 * M[a, b] / (1 + (a == b).astype(float)))
                        - np.array([t for t, x in new])
                        - testpenalty * g
                    )
                )
                < 1.0e-7
            )
            A = np.vstack([A, np.column_stack([-V, taper * g])])
            x0.extend(X)
        if it > 1 and not new:
            continue
        sol = linprog(
            np.r_[np.zeros(N), -1.0],
            A,
            np.zeros(len(A)),
            E,
            F,
            bounds=bounds,
            method="highs-ds",
            options={"primal_feasibility_tolerance": 1.0e-9, "dual_feasibility_tolerance": 1.0e-9},
        )
        if not sol.success:
            print(sol.message)
            return
        M = np.zeros((len(C), len(C)))
        M[a, b] = sol.x[:-1]
        M = 0.5 * (M + M.T)
        z = -sol.fun
        print("margin", z, len(A), flush=True)
        np.savez(wd, M=M, x=sol.x, a=a, b=b, extras=x0)
        if z <= 0:
            return
    print("done", it, z)


if __name__ == "__main__":
    k = int(sys.argv[1])
    run(k, sys.argv[2], os.getenv("WD", "test"))
