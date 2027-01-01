"""A 17-color row bound on a finite horizontal quotient. Vertical neighbors are opposite pairs."""

import cvxpy as cp
import numpy as np
from all import hmatrix


def test(basis, k=16, degree=100):
    F, d = basis
    L = len(F)
    J = d <= degree
    F = F[:, J].astype(float)
    d = d[J]
    s = np.sqrt(F[0])
    F /= s
    a, b, p, l, u = [cp.Variable(len(s)) for _ in range(5)]
    # a normalized AA by 16, b normalized BB, p opposite, l side, u AB normalized by 4
    A, B, P, T, U = [F @ x for x in (a, b, p, l, u)]
    W = cp.Variable()
    D = B + P + (k - 2) * T
    V = np.zeros(L)
    V[0] = 1
    C = A - W * V
    H = D - W * k / 16 * V
    R = U * np.sqrt(k) - W * np.sqrt(k / 16) * V
    cons = [
        a[0] == 1,
        b[0] == 1,
        a[d >= 4] <= 0,
        b[d >= 4] <= 0,
        p <= 0,
        l[d >= 2] <= 0,
        u[d >= 3] <= 0,
        B - P >= 0,
        B + P - 2 * T >= 0,
        cp.SOC(C + H, cp.vstack((C - H, 2 * R))),
    ]
    c = cp.Problem(cp.Maximize(W), cons)
    c.solve(solver="CLARABEL", max_threads=1)
    print(c.status, c.value, 32 / c.value)
    for t, x in zip("abplu", (a, b, p, l, u)):
        vals = x.value / s
        print(t, " ".join(f"{i}/{d[i]} {v:.7g}" for i, v in enumerate(vals) if abs(v) > 1e-6))


if __name__ == "__main__":
    for fold in [True, False]:
        for degree in (5, 20, 100):
            test(hmatrix(fold), 16, degree)
