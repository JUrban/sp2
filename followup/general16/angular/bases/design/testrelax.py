"""Numerical pair relaxation for two equally populated shells and projected energies."""

import numpy as np
from scipy.special import eval_gegenbauer
import cvxpy as cp


def gen(a, b, n=131):
    c = (1 + 2 * (a + b)) / (4 * np.sqrt((1 + a) * (1 + b)))
    return np.unique(np.r_[np.linspace(-1, c, n), [t for t in (0, -0.25, 0.25) if t < c]])


def coeff(t, k):
    return eval_gegenbauer(k, 7, t) / eval_gegenbauer(k, 7, 1.0)


def powers(t):
    y = (1 + t) / 1.25
    return np.stack(
        [y**k for k in range(6, 12)]
        + [
            base
            for base in [
                y**11 * (t + 0.25),
                y**11 * (t + 0.25) ** 2,
                y**11 * (t + 0.25) ** 2 * t,
                y**11 * (t + 0.25) ** 2 * t**2,
                y**11 * (t + 0.25) ** 2 * t**2 * (t - 0.25),
            ]
        ]
    )


def relax(p=0.5, d=0.025, offset=0, n=251, m=18):
    a, b = offset - d * (1 - p) * 2, offset + d * p * 2
    P = [p * 288, (1 - p) * 288]
    Z = np.sqrt([1 + a, 1 + b])
    t = [gen(a, a, n), gen(a, b, n), gen(b, b, n)]
    x = [cp.Variable(len(v), nonneg=True) for v in t]
    c = [cp.sum(u) == mass for u, mass in zip(x, [P[0] - 1, np.prod(P) ** 0.5, P[1] - 1])]
    for k in range(1, m + 1):
        u, v, w = [coeff(y, k) @ s for y, s in zip(t, x)]
        B = cp.bmat([[1 + u, v], [v, 1 + w]])
        c.append(B >> 0)
        if k == 1:
            c.append(B @ (np.sqrt(P) * Z) == 0)
    RHS = powers(np.array([-1, -0.25, 0, 0.25])) @ np.array([1.0, 128.0, 30.0, 128.0])
    L = sum(f * powers(y) @ s for f, y, s in zip([p, 2 * np.sqrt(p * (1 - p)), 1 - p], t, x))
    obj = cp.Variable()
    c.extend([L >= RHS + obj])
    prob = cp.Problem(cp.Maximize(obj), c)
    prob.solve(solver="CLARABEL")
    print(round(d, 5), round(p, 4), offset, prob.status, obj.value)
    if obj.value is not None and d == 0.025:
        print("F", L.value - RHS)
        for y, s in zip(t, x):
            print(
                list(
                    zip(
                        y[s.value > 0.01].round(5).tolist(),
                        s.value[s.value > 0.01].round(4).tolist(),
                    )
                )
            )


if __name__ == "__main__":
    for d in [0, 0.001, 0.005, 0.01, 0.025, 0.05, 0.1, 0.15, 0.2, 0.25]:
        relax(0.5, d)
