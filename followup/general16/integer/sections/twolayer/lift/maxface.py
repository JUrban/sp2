"""Maximize the margin along boundary arcs of the Fourier torus."""

from math import comb
import os, sys
import numpy as np
from scipy.optimize import linprog
from sample import axis
from endpoint import samples
from faces import allcorners, stratum
from tor import polynomials


def vectors(A):
    A = np.array(A)
    W = polynomials(4 * np.vstack([np.ones(8), A]) ** 2 - 2, 32)[0]
    return np.array([W[1 : len(A) + 1] / W[0], W[len(A) + 2 :] / W[0]])


def signed(B, start, end, x):
    return B[int(start == 9), end, x]


def proxy(z):
    return z % 9


def positions(C, q, R):
    i, j = np.triu_indices(len(C))
    idx = np.argsort(q[i] + q[j], kind="stable")
    idx = idx[q[i[idx]] + q[j[idx]] <= R]
    return i[idx], j[idx]


def jets(xmax=8):
    # For one moving coordinate, use exact polynomial interpolation in x.
    P = allcorners()
    x = np.arange(5) / 4
    inverse = np.linalg.inv(x[:, None] ** np.arange(5))
    d1 = inverse[1]
    d2 = inverse[2]
    d3 = -np.arange(5) @ inverse / 2
    for i in range(10):
        for v in (0, 1):
            n = i % 9
            if (v == 0 and n == 0) or (v == 1 and n == 8):
                continue
            X = [stratum(t, v, n) for t in x]
            Y = vectors(X)[int(i == 9)]
            if v == 0 and n == 1:
                yield i, v, "slope", d1 @ Y
            yield i, v, "curve", (d3 if v else d2) @ Y


def alljets():
    # mixed term when precisely two coordinates vanish. Divide coefficient by two.
    x = np.arange(6) / 5
    coeff = np.linalg.inv(x[:, None] ** np.arange(6))[1]
    Y = vectors([stratum(np.sqrt(t), 0, 2, k=2) for t in x])
    J = 0.25 * coeff @ (Y[0] - Y[1])
    for i, v, s, g in jets():
        if not v and i == 2:
            yield i, v, s, g + J
            yield i, v, s, g - J
            continue
        yield i, v, s, g


def zero(i, j, mode=0):
    a, b = sorted((i, j))
    return (
        (a % 9 + b % 9 == 8)
        or (a, b) == (9, 9)
        or (mode >= 1 and (a == 8 or b == 8))
        or (mode >= 2 and (a, b) in [(2, 7), (4, 9), (5, 9)])
    )


def optimize(R=12, n=20, mode=2, power=1, prune=0, steps=60, wd="test"):
    X = samples(n)[::-1].copy()
    L, q, C, I = axis(X)
    u = 1 - X**2 / 4
    gap = u.sum(axis=1)[I % len(X)] / 4
    P = allcorners()
    a, b = positions(C, q, R)

    def row(U, V):
        return 0.5 * (U[..., a] * V[..., b] + U[..., b] * V[..., a])

    N = len(a)
    A = []
    Y = []
    E = []
    F = []
    lab = []

    def eq(r, y):
        E.append([*r, 0.0])
        F.append(y)

    def pos(r, t=0.0, tag=None):
        A.append([*-r, t])
        Y.append(0.0)
        lab.append(tag)

    eq(np.eye(N)[0], 1.0)
    eq(row(P[0], P[0]), 64.0)
    for i in range(10):
        for j in range(i, 10):
            if zero(i, j, mode):
                eq(row(P[i], P[j]), 0.0)
            else:
                pos(row(P[i], P[j]), 0.0)
    for i, v, s, g in alljets():
        for j in range(10):
            if not zero(i, j, mode):
                continue
            r = row(g, P[j])
            if s == "slope":
                eq(r, 0.0)
            elif power == 1:
                pos(r, 1.0, ("jet", i, j, v))
            else:
                pos(r, 0.0)
    print("k", R, n, mode, power, N, "eq", len(E), "in", len(A), flush=True)
    bds = [(None, None if t < 4 else 0.0) for t in q[a] + q[b]] + [(None, 1.0)]
    for it in range(steps):
        sol = linprog(
            np.r_[np.zeros(N), -1.0],
            np.array(A),
            Y,
            E,
            F,
            bounds=bds,
            method="highs-ds",
            options={"primal_feasibility_tolerance": 1.0e-9, "dual_feasibility_tolerance": 1.0e-9},
        )
        if not sol.success:
            print(sol.message)
            return
        M = np.zeros((54, 54))
        M[a, b] = sol.x[:-1]
        M = 0.5 * (M + M.T)
        Z = L @ M @ L.T
        T = gap[:, None] + gap[None, :]
        Z += sol.fun * T**power
        print(it, -sol.fun, np.min(Z), "nz", (abs(M) > 1.0e-9).sum(), flush=True)
        np.savez(wd, M=M, X=X, multipliers=-sol.x[:-1] / 16)
        keep = np.argsort(Z.min(axis=1))[:40]
        for x in keep:
            y = np.argmin(Z[x])
            if Z[x, y] < -1.0e-8:
                pos(row(L[x], L[y]), T[x, y] ** power, (x, y))
        if np.min(Z) >= -1.0e-8:
            break
    for index in np.where(sol.ineqlin.marginals < -1.0e-7)[0]:
        p = lab[index]
        if p and len(p) == 2:
            print(
                round(sol.ineqlin.marginals[index], 4),
                [("+" if I[h] < len(X) else "-", X[I[h] % len(X)].round(3).tolist()) for h in p],
            )
        elif p:
            print(p, sol.ineqlin.marginals[index])
    return sol


if __name__ == "__main__":
    optimize(*map(int, sys.argv[1:]), wd=os.getenv("WD", "test"))
