"""Exploratory phase-only star inequalities on E8, orbit by parity bit."""

import numpy as np
from scipy.optimize import linprog
from frames import axes, co, dual

A = axes()
odd = (A @ A.T // 4) % 2
mark = dual / (2 * co[:, None])


def table(h, l=12, k=50, do_projection=True, do_cost=True, verbose=False):
    u = np.linspace(0, 0.5, k + 1)
    t = abs(A @ h) / 2
    # periodic trigonometric basis in s, s->1-s invariant for value
    # u is theta on [0,.5]. theta= s+q_x
    x = np.arange(l + 1)
    C = np.pi * x * t[:, None]
    F = lambda y: np.cos(np.pi * (y[:, None] - 0.5) * x)
    G = lambda y: np.sin(np.pi * (y[:, None] - 0.5) * x[1:])
    # A(s) - uniform
    # B(s) - sgn(t.r) orientation
    # E(s) - sgn(sin(2*pi*t.r)) orientation at 1/3 strength
    # J(s) - parity times sgn(t.r) at 1/3 strength
    # D(s) - q1 projection
    nvar = 1 + l + 3 * l + (l + 1 if do_projection else 0)
    # A >= |B|+|E|+|J|
    scale = l * 6
    v = -0.5 + np.arange(scale + 1) / scale
    H = np.array(
        [
            np.c_[F(v), -a * G(v), -b * G(v), -c * G(v)]
            for a in [-1, 1]
            for b in [-1, 1]
            for c in [-1, 1]
        ]
    )
    L = H.reshape(-1, 1 + 4 * l)
    if do_projection:
        L = np.r_[np.c_[L, np.zeros((len(L), l + 1))], np.c_[np.zeros((len(v), 1 + 4 * l)), F(v)]]
    xcost = np.zeros(nvar)
    xcost[0] = 1
    if do_projection:
        xcost[-l - 1] = 120 / 256
    X = F(u)
    cf = np.cos(C)
    sf = np.sin(C)
    U = 16 + 2 * cf.sum(axis=0)
    V = 2 * sf[:, 1:].sum(axis=0)
    W = 2 / 3 * (sf[:, 1:] * np.sign(sf[:, 2:3])).sum(axis=0)
    Z = V / 3
    T = np.c_[U * X, V * X[:, 1:], W * X[:, 1:]]
    if not do_cost:
        Z = 0 * Z
    J = Z * X[:, 1:]
    # J only odd harmonics of theta
    Lcost = (np.arange(1, l + 1) % 2) == 1
    J[:, ~Lcost] = 0
    L[:, 3 * l + 1 :][:, :l][:, ~Lcost] = 0
    E = (-1) ** np.r_[x, x[1:], x[1:]]
    if do_projection:
        M = np.unique(np.round(16 + 4 * odd @ cf, 10), axis=0)
        if verbose:
            print(len(M), "projection rows")
        Y = (M[:, None, :] * F(u + 1)[None, :, :]).reshape(-1, l + 1)
        R = np.r_[np.c_[T, J, np.zeros_like(X)], np.c_[np.tile(np.c_[T * E, J], (len(M), 1)), Y]]
    else:
        R = np.r_[np.c_[T, J], np.c_[T * E, J]]
    b = np.r_[np.zeros(len(L)), np.full(len(R), 256)]
    res = linprog(xcost, -np.r_[L, R], -b, bounds=(None, None))
    if verbose:
        print(np.round(res.x, 3))
    return res.fun


def test():
    rng = np.random.default_rng(16)
    return [
        np.zeros(8),
        *mark,
        *[rng.dirichlet(np.ones(9))[1:] @ mark for i in range(3)],
        *[mark[0] * i / 10 for i in range(1, 10)],
        *[mark[-1] * i / 10 for i in range(1, 10)],
    ]


if __name__ == "__main__":
    for h in test():
        print(
            round(np.linalg.norm(h), 3),
            *(round(table(h, 6, 25, p, j), 4) for p, j in [(0, 1), (1, 0), (1, 1)]),
            flush=True,
        )
