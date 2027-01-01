"""Independent finite grid counts and two-site area/angle checks in dimensions 2 to 24."""

from collections import defaultdict
from functools import reduce
from itertools import combinations, product
from math import gamma, pi, sqrt
from operator import xor

import numpy as np
from scipy.integrate import quad
from scipy.special import betainc


def grid():
    # Coordinates are doubled. Build L and the 135 frames directly.
    roots = defaultdict(list)
    contacts = []
    E = np.eye(16, dtype=np.int16)
    for x in E:
        contacts.extend((4 * x, -4 * x))
    for i, j in combinations(range(16), 2):
        for a, b in product([2, -2], repeat=2):
            roots[0, i ^ j].append(a * E[i] + b * E[j])
    for I in combinations(range(16), 4):
        if reduce(xor, I) == 0:
            for signs in product([-2, 2], repeat=4):
                x = np.zeros(16, dtype=np.int16)
                x[list(I)] = signs
                contacts.append(x)
    for signs in product([1, -1], repeat=16):
        if sum(signs) % 4 == 0 and reduce(xor, (i for i in range(16) if signs[i] < 0), 0) == 0:
            contacts.append(signs)
    for f, b in product(range(1, 16), range(2)):
        I = [i for i in range(16) if (f & i).bit_count() % 2 == b]
        for s in product([1, -1], repeat=8):
            if sum(s) % 4 == 0:
                x = np.zeros(16, dtype=np.int16)
                x[I] = s
                t = reduce(xor, (i for i in I if x[i] < 0), 0)
                roots[f, t].append(x)
    R = np.asarray(list(roots.values()), dtype=np.int16)
    S = np.asarray(contacts, dtype=np.int16)
    assert S.shape == (4320, 16) and R.shape == (135, 32, 16)
    assert np.unique(S, axis=0).shape == S.shape
    assert np.unique(R.reshape(-1, 16), axis=0).shape == S.shape
    assert np.all((R * R).sum(2) == 8) and np.all((S * S).sum(1) == 16)
    assert np.all(np.abs(R @ R.transpose(0, 2, 1)).sum(2) == 16)
    # Check every monomial of degrees 2 and 4 by a matrix on ordered pairs.
    V = R.reshape(-1, 16).astype(np.int64)
    assert np.array_equal(V.T @ V, 4 * 540 * E)
    pairs = (V[:, :, None] * V[:, None, :]).reshape(-1, 256)
    fourth = pairs.T @ pairs
    for i, j, k, l in product(range(16), repeat=4):
        v = (i == j and k == l) + (i == k and j == l) + (i == l and j == k)
        assert fourth[i * 16 + j, k * 16 + l] == 16 * 60 * v
    for start in range(0, len(S), 90):
        A = S[start : start + 90]
        m = (A @ R.reshape(-1, 16).T).reshape(len(A), 135, 32)
        assert np.all(m % 4 == 0) and np.max(np.abs(m)) == 8
        profile = (m == -4).sum(2)
        assert np.all((profile == 8).sum(1) == 120) and np.all((profile == 0).sum(1) == 15)
        assert np.all((m == -8).sum((1, 2)) == 30)
    print("grid contacts", len(S), "frames", len(R), "roots per frame", R.shape[1])
    print("all second and fourth moments exact")
    print("each contact has 120 active frames with 8 joins, 15 inactive frames")
    print("external candidates", 120 * len(S), "total", 121 * len(S))


def unit(d):
    return pi ** (d / 2) / gamma(1 + d / 2)


def cells():
    for d in (2, 3, 4, 8, 16, 24):
        for R, t in ((sqrt(2), 1), (sqrt(3), 1), (sqrt(3), 1.31), (1.96, 1.8)):
            h = sqrt(R**2 - t**2)
            cap = 0.5 * betainc((d - 1) / 2, 0.5, (h / R) ** 2)
            pair = 2 * t * unit(d - 1) * h ** (d - 1) / d
            balls = 2 * unit(d) * R**d
            grouped = balls * (1 - cap) + pair
            overlap = (
                2
                * unit(d - 1)
                * quad(
                    lambda x: (R * R - x * x) ** ((d - 1) / 2), t, R, epsrel=1e-13, epsabs=1e-13
                )[0]
            )
            assert abs(grouped - (balls - overlap)) < 1e-12 * balls
            # The pair-cell angle at either endpoint from the cone formula.
            f = lambda x: (1 + x * x) ** (-d / 2)
            frac = quad(f, t / h, np.inf, epsrel=1e-13, epsabs=1e-13)[0] / (
                2 * quad(f, 0, np.inf, epsrel=1e-13, epsabs=1e-13)[0]
            )
            assert abs(frac - cap) < 1e-12
        print("two-site unions and endpoint fractions", d, "pass")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    grid()
    cells()
