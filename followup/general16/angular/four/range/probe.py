"""Small univariate trial law for testing the lift."""

from fractions import Fraction as Q
import sys
import cvxpy as cp
import numpy as np
from math import comb
from upper import coefficients
from law import product
from mobius import uniform, build
from squares import verify


def normalized(d):
    u = [{0: 1}, {1: 1}]
    from law import combine

    for i in range(1, d):
        a = combine({}, product(u[-1], {1: 1}), Q(2 * i + 14, i + 14))
        u.append(combine(a, u[-2], -Q(i, i + 14)))
    return u


def fit(N, d, h0=10, detail=True):
    size = d + 1 - h0
    z = cp.Variable(size)
    s = cp.Variable()
    c = [z >= s]
    P = normalized(d // 2)
    B = [
        float(comb(k + 15, 15) - (comb(k + 13, 15) if k >= 2 else 0)) ** 0.5
        for k in range(d // 2 + 1)
    ]
    for i, q in enumerate([{0: 1}, {0: 1, 1: -1, 2: -2}]):
        w = d // 2 + 1 - i
        A = np.zeros((size + 1, w, w))
        for a in range(w):
            for b in range(w):
                T = product(product(P[a], P[b]), q)
                v = coefficients(T) + [Q(0)] * d
                A[0, a, b] = float(N * v[0] - sum(T.values()))
                A[1:, a, b] = v[h0 : d + 1]
                A[:, a, b] *= B[a] * B[b] / float(N)
        c.append(A[0] + sum(z[j] * A[j + 1] for j in range(size)) >> s * np.eye(w))
    prob = cp.Problem(cp.Maximize(s), c)
    prob.solve(solver="CLARABEL", tol_gap_abs=1.0e-10, tol_gap_rel=1.0e-10, tol_feas=1.0e-10)
    Z = [Q(round(x * 10**10), 10**10) for x in z.value]
    if detail:
        print(N, d, s.value, Z, flush=True)
    H = []
    for j in range(d + 1):
        a = coefficients({j: 1})
        H.append(uniform(j) + sum(w * u for w, u in zip(Z, a[h0:])) / Q(N))
    return H


def test(N, d, h0):
    H = fit(N, d, h0)
    L = build(N, H)
    L.Y = {k: x * (1 << 150) for k, x in L.Y.items()}
    for n in (2, 3, 4):
        try:
            verify(L, n, detail=False)
        except AssertionError as e:
            print("fail", n, e, flush=True)


if __name__ == "__main__":
    test(*map(int, sys.argv[1:4]))
