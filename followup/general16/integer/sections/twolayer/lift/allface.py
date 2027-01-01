"""Necessary value and Hessian inequalities for unrestricted displacement orbits."""

import numpy as np
from math import comb, cos, sin, pi, prod
from functools import lru_cache
import twelve, general, margin
import os, sys


def orbit(d):
    if d[0] % 2:
        return 10 + (sum(v % 8 in (3, 5) for v in d) % 2)
    return sum(v % 4 == 2 for v in d) or (9 * (sum(d) // 4 % 2))


def K(p, a):
    return sum((-1) ** i * comb(p, i) * comb(7 - p, a - i) for i in range(a + 1)) / comb(7, a)


@lru_cache(None)
def jets(d):
    if d[0] % 2:
        n = sum(v * v for v in d)
        Z = [v * (-1) ** (v // 2) for v in d]
        J = sum(Z) / 8
        H = (sum(Z) ** 2 - n) / 112
        Y = np.zeros((10, 2))
        Y[0, 1] = -n / 16
        Y[9, 1] = n / 16
    else:
        J = 0.0
        H = 0.0
        Y = np.zeros((10, 2))
        a = [v for v in d if v % 4 == 2]
        p = len(a)
        h = sum(v * v for v in a)
        e = sum(v * v for v in d) - h
        for n in range(10):
            for t in range(2):
                k = n % 9 - 1 + t
                if 0 <= k <= 7:
                    Y[n, t] = (
                        -((h * (2 * t - 1) * K(p - 1, k) if h else 0) + (e * K(p, k) if e else 0))
                        / 16
                    )
    ft = [round(cos(v * pi / 4), 14) for v in d]
    dt = [m * 0.5 * round(sin(m * pi / 4), 14) for m in d]
    v = prod(ft)
    diag = -sum(m * m for m in d) * v / 64
    grad = sum(z * prod(ft[:i] + ft[i + 1 :]) for i, z in enumerate(dt)) / 8
    cross = (
        sum(
            dt[i] * dt[j] * prod(ft[k] for k in range(8) if k != i and k != j)
            for i in range(8)
            for j in range(8)
            if i != j
        )
        / 56
    )
    return J, H, Y, np.array([grad, diag, cross])


def setup(R, level):
    C = sorted(general.orbits(R), key=lambda d: sum(v * v for v in d))
    q = np.array([sum(v * v for v in d) // 4 for d in C])
    U, V, _ = twelve.face()
    rho = np.array([orbit(x) for x in C])
    P = twelve.single()[0][:, rho]
    a, b = np.triu_indices(len(C))
    good = [
        k
        for k, (i, j) in enumerate(zip(a, b))
        if (q[i] + q[j] <= R and (i == j == 0 or tuple(sorted([rho[i], rho[j]])) not in V))
    ]
    good = sorted(good, key=lambda t: q[a[t]] + q[b[t]])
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

    eq(np.eye(1, len(a))[0], 1, "scale")
    for i, j in U:
        eq(row(P[i], P[j]), 64 * (i == j == 0), ("zero", i, j))
    for i in range(12):
        for j in range(i, 12):
            if (i, j) not in U:
                A.append(row(P[i], P[j]))
    J, H, Y, M = map(np.array, zip(*(jets(d) for d in C)))
    if level >= 1:
        for i, j in U:
            if i == 1:
                eq(row(J, P[j]), 0, ("slope", i, j))
    if level >= 3:
        for i in range(10):
            for v in range(2):
                if (v == 0 and i % 9 == 0) or (v == 1 and i == 8):
                    continue
                for sign in [1, -1] if i == 2 and v == 0 else [0]:
                    for j in range(12):
                        if (i or j) and (min(i, j), max(i, j)) in U:
                            A.append(row(Y[:, i, v] + sign * H, P[j]))
    if level >= 2:
        for i, j in U:
            if j < 10:
                continue
            grad, diag, cross = M.T * np.where(rho >= 10, 21 - 2 * j, 1)
            eq(row(grad, P[i]), 0, ("mid", i, j))
            if level >= 4:
                A.append(row(diag - 0.5 * cross, P[i]))
                D = row(diag + 3.5 * cross, P[i])
                if i == j:
                    A.append(D + 4 * row(grad, grad))
                    A.append(D - 4 * row(grad, grad))
                else:
                    A.append(D)
    A = np.array(A)
    E = np.array(E)
    F = np.array(F)
    bounds = [(None, None if t < 4 else 0.0) for t in q[a] + q[b]]
    return C, q, a, b, row, E, F, A, bounds, labs


def run(R, n, mode=0, steps=80, level=4):
    margin.setup = setup
    margin.axis = lambda X: general.character(X, R)[:4]
    return margin.run(R, n, mode, steps, os.getenv("WD", "test"), level)


if __name__ == "__main__":
    run(*map(int, sys.argv[1:]))
