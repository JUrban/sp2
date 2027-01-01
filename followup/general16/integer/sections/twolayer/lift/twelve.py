"""Find support of the optimal face on H/2D8 times H/2D8."""

import numpy as np
from math import comb
from scipy.optimize import linprog
from itertools import combinations_with_replacement


def single():
    # Order displacement classes by minimum norm, beginning with 0,...,8 unit entries.
    norb = list(range(9)) + [4, 2, 4]
    # Frequency 9 is the phase reversed origin, 10 and 11 are the two midpoints.
    S = []
    for a in range(10):
        w = a % 9
        C = [
            sum((-1) ** i * comb(w, i) * comb(8 - w, j - i) for i in range(j + 1)) / comb(8, j)
            for j in range(9)
        ]
        p = int(a == 0) - int(a == 9)
        S.append(C + [1, p, p])
    for s in [1, -1]:
        S.append([1] + [0] * 8 + [-1, s / 16, -s / 16])
    S = np.array(S)
    masses = [1] + [2 * comb(8, i) for i in range(1, 9)] + [1, 256, 256]
    G = S @ np.diag(masses) @ S.T
    assert np.max(np.abs(G - np.diag(np.diag(G)))) < 1.0e-10
    return S, np.array(norb)


def face():
    F, q = single()
    i, j = np.triu_indices(12)
    G = 0.5 * (F[i[:, None], i] * F[j[:, None], j] + F[j[:, None], i] * F[i[:, None], j])
    eq = q[i] + q[j] < 4
    A = np.vstack([G[:, eq].T, np.eye(len(i))[0]])
    b = np.zeros(A.shape[0])
    b[0] = 64.0
    b[-1] = 1.0
    H = np.eye(len(i))
    X = np.vstack([H, G.T])
    cand = np.ones(len(X), dtype=bool)
    sols = []
    while True:
        t = linprog(-X[cand].sum(axis=0), -G.T, np.zeros(len(i)), A, b)
        assert t.success, t.message
        if t.fun > -1.0e-7:
            break
        cand[(X @ t.x) > 1.0e-7] = False
        sols.append(t.x)
    u = ~cand[: len(i)]
    v = ~cand[len(i) :]
    lab = list(zip(i.tolist(), j.tolist()))
    return [lab[z] for z in np.where(u)[0]], [lab[z] for z in np.where(v)[0]], sols


def orbit(w):
    i, j = w
    if j < 0:
        return 10 + (i % 2)
    if i:
        return i
    return 9 * (j % 2)


if __name__ == "__main__":
    u, v, S = face()
    print(len(u), u)
    print(len(v), v)
    print(len(S))
