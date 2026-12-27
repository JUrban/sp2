"""Numerical Delsarte search for the upper bound at squared distance six and in the projection."""

import json
import numpy as np
from scipy.optimize import linprog
import warnings


def zonal(t, k, n):
    b = [np.ones_like(t), t]
    for j in range(1, k):
        b.append(((2 * j + n - 2) * t * b[-1] - j * b[-2]) / (j + n - 2))
    return np.stack(b, axis=1)


def cap(s, k, n):
    t = np.r_[np.linspace(-1, 1 - 5 / s, 20001), 1 - np.arange(2, 5) / s]
    if n == 15 and k == 7:
        t = np.r_[np.linspace(-1, -1 / 3, 20001), [-1 / 15, 3 / 15, 7 / 15]]
    if n == 15 and k == 16:
        t = np.r_[np.linspace(-1, 3 / 23, 20001), [7 / 23, 11 / 23, 15 / 23]]
    M = zonal(t, k, n)[:, 1:]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = linprog(
            np.ones(k),
            A_ub=M,
            b_ub=-np.ones_like(t),
            options={
                "threads": 1,
                "primal_feasibility_tolerance": 1e-8,
                "dual_feasibility_tolerance": 1e-8,
            },
        )
    assert r.success
    return [10000] + np.rint(10100 * r.x).astype(int).tolist()


if __name__ == "__main__":
    print(json.dumps([cap(6, 16, 16), cap(6, 7, 15), cap(6, 16, 15)]))
