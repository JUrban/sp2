"""Necessary linear constraints on a sharp signed-cube Fourier proof."""

import numpy as np
from maxface import alljets, positions, samples, axis
import twelve
from scipy.optimize import linprog
import sys, os


def setup(qmax=64, level=3):
    X = samples(1)[::-1]
    L, q, C, I = axis(X)
    U, V, _ = twelve.face()
    F = twelve.single()[0]
    rho = np.array([twelve.orbit(x) for x in C])
    P = F[:, rho]
    a, b = positions(C, q, qmax)
    good = np.array([i == j == 0 or tuple(sorted([rho[i], rho[j]])) not in V for i, j in zip(a, b)])
    a, b = a[good], b[good]

    def row(x, y):
        return 0.5 * (x[..., a] * y[..., b] + x[..., b] * y[..., a])

    A = []
    E = []
    F = []
    labs = []

    def eq(r, y=0, tag=None):
        E.append(r)
        F.append(y)
        labs.append(tag)

    eq(np.eye(len(a))[0], 1, "scale")
    for i, j in U:
        eq(row(P[i], P[j]), 64 * (i == j == 0), ("zero", i, j))
    for i in range(12):
        for j in range(i, 12):
            if (i, j) not in U:
                A.append(row(P[i], P[j]))
    if level >= 1:
        J = np.array([1.0 - i / 2 if j == -1 else 0.0 for i, j in C])
        for i, j in U:
            if i == 1:
                eq(row(J, P[j]), 0, ("slope", i, j))
    if level >= 2:
        for i, j in U:
            if j < 10:
                continue
            s = 21 - 2 * j
            J = np.array(
                [
                    s * (4 - 2 * r) * (-1) ** r / 16 if t < 0 else (-1) ** t * int(r == 1)
                    for r, t in C
                ]
            )
            eq(row(J, P[i]), 0, ("mid", i, j))
    hess = []
    if level >= 3:
        for i, v, s, g in alljets():
            if s == "slope":
                continue
            for j in range(12):
                if (i or j) and (min(i, j), max(i, j)) in U:
                    hess.append(row(g, P[j]))
    if level >= 4:
        for i, j in U:
            if j < 10:
                continue
            s = 21 - 2 * j
            J = (
                np.array(
                    [
                        s * (4 - 2 * r) * (-1) ** r / 16 if t < 0 else (-1) ** t * int(r == 1)
                        for r, t in C
                    ]
                )
                / 8
            )
            diag = np.array(
                [
                    -s * (1 + r) * (-1) ** r / 128 if t < 0 else (-1) ** t * (-t / 4) * int(r == 0)
                    for r, t in C
                ]
            )
            cross = np.array(
                [
                    s * (0.25 - r / 4 + r * (r - 1) / 14) * (-1) ** r / 16
                    if t < 0
                    else (-1) ** t * int(r == 2) / 28
                    for r, t in C
                ]
            )
            hess.append(row(diag - 0.5 * cross, P[i]))
            D = row(diag + 3.5 * cross, P[i])
            if i == j:
                hess.append(D + 4 * row(J, J))
                hess.append(D - 4 * row(J, J))
            else:
                hess.append(D)
    N = len(a)
    A = np.array(A + hess)
    E = np.array(E)
    F = np.array(F)
    bounds = [(None, None if t < 4 else 0.0) for t in q[a] + q[b]]
    return C, q, a, b, row, E, F, A, bounds, labs


def linear(R, level):
    C, q, a, b, row, E, F, A, bounds, labs = setup(R, level)
    c = np.zeros(len(a))
    sol = linprog(c, -A, np.zeros(len(A)), E, F, bounds=bounds)
    print(R, level, len(a), np.linalg.matrix_rank(E), len(A), sol.success, flush=True)
    if os.getenv("SHOW") and sol.success:
        for i, j, t in zip(a, b, sol.x):
            if abs(t) > 1e-8:
                print(C[i], C[j], round(t, 8))
    return sol


if __name__ == "__main__":
    for k in map(int, sys.argv[1:]):
        for level in range(4):
            linear(k, level)


def farkas(R, level=3, price=None):
    C, q, a, b, row, E, F, A, bounds, labs = setup(R, level)
    T = np.vstack([E, A]).T
    T[np.abs(T) < 1.0e-10] = 0
    free = (q[a] + q[b]) < 4
    B = np.vstack([T[free], np.r_[F, np.zeros(len(A))]])
    h = np.r_[np.zeros(free.sum()), 1.0]
    c = np.r_[np.zeros(len(E)), np.ones(len(A))]
    if price is not None:
        c[len(E) :] = price
    res = linprog(
        c,
        -T[~free],
        np.zeros((~free).sum()),
        B,
        h,
        bounds=[(None, None)] * len(E) + [(0, None)] * len(A),
    )
    print(R, res.message, res.fun)
    if res.success:
        z = res.x
        print(
            [
                (labs[i] if i < len(E) else int(i - len(E)), round(float(z[i]), 5))
                for i in np.flatnonzero(abs(z) > 1.0e-8)
            ]
        )
    return res
