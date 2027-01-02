"""Numerical check of (3.2) and (3.3) in 16 dimensions. No proof uses floats.

Use the sampling lattice 2 Z^16 to check one height integral and its
full gradient at a complex frequency. The primal sum factors into 16
independent theta sums at each quadrature node. For the other side,
sum the pole formula directly over the nearest reciprocal points.
"""

from itertools import combinations, product
import numpy as np
from scipy.special import roots_legendre


def primal(y, xi, lam, r, upper, order, radius):
    v, w = roots_legendre(order)
    v = (1 + v) * (upper / 2)
    k = (2 * np.arange(-radius, radius + 1))[:, None]
    d = k + y
    phases = np.exp(1j * np.pi * (r * d * d / 2 - 2 * k * xi))
    g = np.exp(-np.pi * v[:, None, None] * d**2) * phases
    rows = g.sum(axis=1)
    val = rows.prod(axis=1)
    grad = ((g * d).sum(axis=1) / rows) * val[:, None]
    grad *= np.pi * (1j * r - 2 * v)[:, None]
    factor = w * (upper / 2) * v**6 * np.exp(-np.pi * lam / v)
    return factor @ np.column_stack([val, grad])


def shifts(n):
    yield np.zeros(n)
    for count in (1, 2):
        for inds in combinations(range(n), count):
            for signs in product([-0.5, 0.5], repeat=count):
                h = np.zeros(n)
                h[list(inds)] = signs
                yield h


def dual(y, xi, lam, r, upper):
    h = np.array(list(shifts(len(y))))
    z = xi - r * y / 2 - h
    q = lam + (z**2).sum(axis=1)
    phase = np.exp(1j * np.pi * (r * y @ y / 2 + 2 * (z @ y)))
    val = phase * np.exp(-np.pi * q / upper) / (np.pi * q * 2 ** len(y))
    grad = (val * (2j * np.pi + r * (np.pi / upper + 1 / q)))[:, None] * z
    return np.r_[np.sum(val), grad.sum(axis=0)]


def check():
    j = np.arange(16) + 1
    y = 0.09 * np.cos(3 * j)
    xi0 = 0.02 * np.sin(j) + 0.022j * np.cos(4 * j)
    for r, lam in [(-1, 0.25), (1, 0.25), (0, 0.5), (-2, 1.5), (2, 1.5)]:
        xi = xi0 + r * y / 2
        upper = 0.028
        rhs = dual(y, xi, lam, r, upper)
        for order, radius in [(100, 26), (168, 33)]:
            lhs = primal(y, xi, lam, r, upper, order, radius)
            errors = np.abs(lhs / rhs - 1)
            assert np.max(errors) < 1e-9
            print(
                f"r={r:2}, lambda={lam:4}, nodes={order}, cutoff={radius}: "
                f"value and 16 derivatives agree within 1e-9"
            )


if __name__ == "__main__":
    check()
