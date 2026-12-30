"""Numerical design test on the span of two points. Zero reports any solver failure."""

import numpy as np
from scipy.optimize import linprog
from math import prod


def F(r, s, k):
    return np.array([r**i * s**j for i in range(k + 1) for j in range(0, k + 1 - i, 2)])


def H(k):
    return np.array(
        [
            prod(range(1, i, 2)) * prod(range(1, j, 2)) / prod(range(16, 16 + i + j, 2))
            if i % 2 == 0
            else 0
            for i in range(k + 1)
            for j in range(0, k + 1 - i, 2)
        ]
    )


def optimize(t, k=5, n=80):
    a, b = np.sqrt((1 + t) / 2), np.sqrt((1 - t) / 2)
    r = np.linspace(-1, min(0.25 / max(1e-10, a), 1), n + 1)
    s = np.linspace(0, 1, n + 1)[:, None] * np.minimum(np.sqrt(1 - r**2), (0.25 - a * r) / b)
    V = F(np.broadcast_to(r, s.shape).ravel(), s.ravel(), k)
    L = F(a, b, k) * 2
    c = np.zeros(len(V.T) + 1)
    c[-1] = 1
    sol = linprog(c, A_eq=np.c_[V, -H(k)], b_eq=-L, method="highs")
    return sol.fun


if __name__ == "__main__":
    for t in np.linspace(-1, 0.25, 26):
        print(f"{t:+.3f}", *(round(optimize(t, k, n=60) or 0, 3) for k in [3, 4, 5]))
