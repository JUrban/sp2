"""Two odd polynomials with scalar products of marks as coefficients."""

import cvxpy as cp
import numpy as np


def solve(dist=2, d=7, x=0.5):
    m = dist + 1
    gamma = 103 / 13
    A = cp.Variable((m, m), PSD=True)
    B = cp.Variable((m, m), PSD=True)
    Z = lambda t: t + (t * t - gamma) * A + B
    val = -cp.diag(Z(-4))
    con = [val >= 0]
    deg = [d] * dist + [8]
    for i in range(m):
        for j in [i, i + 1]:
            if j == m:
                continue
            con.append(2 * Z(-3)[i, j] + (6 / deg[i]) * val[i] + (6 / deg[j]) * val[j] >= 0)
    prob = cp.Problem(cp.Minimize(Z(x)[0, 0]), con)
    prob.solve(solver="CLARABEL")
    return prob.value, A.value, B.value


if __name__ == "__main__":
    for d in (6, 7):
        for k in range(1, 9):
            c, a, b = solve(k, d)
            print(k, d, c, np.diag(a).round(3), np.diag(b).round(3))
