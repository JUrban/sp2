"""Exact stress tests for the tensor contractions in design.tex.

The input arrays do not obey separation. These are identity tests only.
"""

import numpy as np
from fractions import Fraction as F


def integers(a):
    # Object dtype with Python integers for all large contractions.
    return np.asarray(a).astype(object)


def rowdot(a, b):
    return (a * b).sum(axis=1)


def tensor_checks(rng):
    # A centered array at scale 4 with exactly the required second moment.
    # Reflect each batch of four rows across a balanced sign vector.
    p = np.repeat(np.eye(16, dtype=int), 9, axis=0)
    p = np.r_[p, -p]
    for _ in range(2):
        rng.shuffle(p)
        groups = p.reshape(72, 4, 16)
        u = np.array([1, -1, 1, -1])
        p = (2 * groups - u[:, None] * (u @ groups)[:, None, :]).reshape(288, 16)
    rng.shuffle(p)
    assert np.sum(p * p) == 288 * 16 and np.all(p.sum(0) == 0)
    p = integers(p) * 2
    unit = 64
    b = (p[::2] + p[1::2]) // 2
    v = (p[::2] - p[1::2]) // 2
    Z = rowdot(p, p) - unit
    r, q, h = rowdot(b, b), rowdot(v, v), rowdot(b, v)
    d = r + q - unit
    C, Y = b @ p.T, v @ p.T
    Gram = p @ p.T
    assert (2 * d**2 + 8 * h**2).sum() == (Z**2).sum() and sum(d) == 0
    e3 = (Gram**3).sum()
    e4 = (Gram**4).sum() - 864 * unit**4 - 6 * (Z**2).sum() * unit**2
    assert e3 > 0 and e4 > 0

    # Inner products expressed in multiples of 1/unit.
    E3bvv = (C * Y**2).sum(axis=1)
    E4bbvv = (C**2 * Y**2).sum(axis=1) - (r * q + 2 * h**2) * unit**2
    E4vvvv = (Y**4).sum(axis=1) - 3 * q**2 * unit**2
    E4bbbb = (C**4).sum(axis=1) - 3 * r**2 * unit**2
    assert 6 * E3bvv.sum() + 2 * (C**3).sum() == e3
    assert 2 * (E4vvvv + 6 * E4bbvv + E4bbbb).sum() == e4 + 3 * unit**2 * (Z**2).sum()
    # Direct sum on all third points, excluding endpoints.
    D = (Z[:, None] + Z[None, :]) // 2 + unit // 4 - Gram
    assert np.all(Z % 2 == 0)
    D2 = D[::2] * D[1::2] * (h[:, None] - Y) ** 2
    D2[np.arange(144), np.arange(144) * 2] = 0
    D2[np.arange(144), np.arange(144) * 2 + 1] = 0
    assert np.all(d % 2 == 0)
    a = unit // 4 + d // 2
    pure = q * (F(51, 8) * unit * d - F(7, 8) * unit * r + F(9, 2) * d**2 + 3 * (d - r) ** 2) * unit
    pure += (
        288 * a**2 + 72 * a * unit + 18 * r * unit + 2 * unit**2 - 108 * q * unit
    ) * h**2 - 288 * h**4
    E2vv = (Y**2).sum(axis=1) - 18 * q * unit
    E2bv = (C * Y).sum(axis=1) - 18 * h * unit
    E2bb = (C**2).sum(axis=1) - 18 * r * unit
    R2 = (a**2 - 6 * h**2) * E2vv + 4 * a * h * E2bv + h**2 * E2bb
    R3 = -2 * a * E3bvv - 2 * h * (C**2 * Y).sum(axis=1) + 4 * h * (Y**3).sum(axis=1)
    RZ = a * (Z * Y**2).sum(axis=1) - 2 * a * h * (Z * Y).sum(axis=1)
    RZ += ((-Z * C + (Z // 2) ** 2) * (h[:, None] - Y) ** 2).sum(axis=1)
    assert np.all(D2.sum(axis=1) == pure + R2 + R3 + E4bbvv - E4vvvv + RZ)


def movement(rng):
    u = integers(rng.integers(-2, 3, (144, 16)))
    b = integers(rng.integers(-3, 4, (144, 16)))
    b[::2] = -b[1::2]
    h = rowdot(u, b)
    G = u @ u.T
    beta = h[:, None] - u @ b.T
    U = (G**2 * beta**2).sum()
    L = -(G * beta * beta.T).sum()
    M = u.T @ u
    T = sum(x[:, None, None] * x[None, :, None] * y[None, None, :] for x, y in zip(u, b))
    J = sum(a * x[:, None, None] * x[None, :, None] * x[None, None, :] for x, a in zip(u, h))
    T3 = T + T.swapaxes(1, 2) + T.swapaxes(0, 2)
    cross = (T * T.swapaxes(1, 2)).sum()
    assert 6 * cross == (T3**2).sum() - 3 * (T**2).sum()
    assert 3 * (J * T).sum() == (J * T3).sum()
    U1 = ((G**2).sum(axis=1) * h**2).sum()
    U2 = (G**2 * (u @ b.T) ** 2).sum()
    assert U == U1 + U2 - 2 * (J * T).sum()
    assert L == 2 * (h * rowdot(b @ M, u)).sum() - ((h @ u) ** 2).sum() - cross


if __name__ == "__main__":
    rng = np.random.default_rng(16)
    for _ in range(4):
        tensor_checks(rng)
        movement(rng)
    print("verified exact identities on 576 pairs, 4 arrays of motions")
