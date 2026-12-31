"""The independent, weaker relaxation of the local three-sphere count."""

import numpy as np, cvxpy as cp, itertools


def zonal(d, t, n):
    if n == 0:
        return 1.0
    a, b = 1.0, t
    for j in range(1, n):
        a, b = b, ((2 * j + d - 2) * t * b - j * a) / (j + d - 2)
    return b


def run(d=15, lo=-6, hi=2, q=6, step=1, deg=24):
    I = list(range(lo, hi + 1, step)) + [q]
    J = [i for i in I if abs(i) < q]
    T = {}
    for i, j, k in itertools.combinations_with_replacement(I, 3):
        if q**3 + 2 * i * j * k - q * (i * i + j * j + k * k) < 0:
            continue
        if -q == i and -q == j and k != q:
            continue
        T[i, j, k] = cp.Variable(nonneg=True)
    F = lambda *a: T.get(tuple(sorted(a)), 0.0)
    A = [F(q, q, q) == 1]
    p = [F(q, i, i) for i in I]
    for k in range(deg + 1):
        m = [
            [
                sum(
                    F(i, j, l)
                    * (
                        zonal(
                            d - 1, (q * l - i * j) / np.sqrt((q * q - i * i) * (q * q - j * j)), k
                        )
                        if k
                        else 1.0
                    )
                    for l in I
                    if tuple(sorted((i, j, l))) in T
                )
                for j in (J if k else I)
            ]
            for i in (J if k else I)
        ]
        A.append(cp.bmat(m) >> 0)
        A.append(sum(pp * zonal(d, i / q, k) for pp, i in zip(p, I)) >= 0)
    if -q in I:
        for i in I:
            if -i in I:
                A.append(F(i, -i, -q) <= F(i, i, q))
    prob = cp.Problem(cp.Maximize(sum(p)), A)
    y = prob.solve(solver="CLARABEL", tol_gap_abs=1e-7)
    print(d, q, I, len(T), y, prob.status, np.round([pp.value for pp in p], 4), flush=True)


if __name__ == "__main__":
    for d in (15, 16):
        for step in (2, 1):
            run(d, step=step, deg=14)
