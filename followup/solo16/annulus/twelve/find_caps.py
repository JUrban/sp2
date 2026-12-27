"""Numerical Delsarte search for three spherical codes."""

import json
import numpy as np
from scipy.optimize import linprog
import warnings


def zonal(t, k):
    b = [np.ones_like(t), t]
    for j in range(1, k):
        b.append(((2 * j + 14) * t * b[-1] - j * b[-2]) / (j + 14))
    return np.stack(b, axis=1)


def cap(s, k):
    t = np.r_[np.linspace(-1, 1 - 6 / s, 20001), 1 - np.arange(2, 6) / s]
    M = zonal(t, k)[:, 1:]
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
    print(json.dumps({s: cap(s, k) for s, k in [(6, 15), (8, 19), (10, 24)]}))
