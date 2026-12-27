"""Propose univariate and two-color coefficients. Verify contacts.json separately."""

import numpy as np
from math import sqrt
from scipy.optimize import linprog
import cvxpy as cp
import json
from pathlib import Path

cut = 1.945
E = 10**8


def gang(t, k, d):
    v = [np.ones_like(t), t]
    for j in range(1, k):
        v.append(((2 * j + d - 2) * t * v[-1] - j * v[-2]) / (j + d - 2))
    return np.stack(v, axis=-1)[:, 1:]


def propose():
    r = cut**2 / 4
    s = 4 - r
    q = np.arange(-2, 2) / 3
    w = np.concatenate([np.linspace((j - 1) / 3, (j - r) / s, 181) for j in range(-1, 3)])
    allw = np.r_[w, np.linspace(-1, (-cut - r) / s, 321)]
    mix = np.concatenate(
        [np.linspace(-(1 + j) / 3, -(cut / 2 + j) / sqrt(3 * s), 181) for j in (0, 1)]
    )
    k = 4
    A, B, C = [gang(t, k, 15) for t in (q, w, mix)]
    a, b, c = [cp.Variable(k) for _ in range(3)]
    p = cp.Problem(
        cp.Minimize(cp.sum(a + b) / 2),
        [A @ a <= -1.0e-5, B @ b <= -1.0e-5, C @ c <= -1.00002]
        + [cp.SOC(a[j] + b[j] - 0.00001, cp.hstack([a[j] - b[j], 2 * c[j]])) for j in range(k)],
    )
    p.solve(solver="CLARABEL", max_threads=1)
    print("Product", p.value**2)
    cap = linprog(
        np.ones(5),
        A_ub=gang(allw, 5, 15),
        b_ub=np.full(len(allw), -1.00005),
        options={"primal_feasibility_tolerance": 1.0e-10},
    )
    assert cap.success
    print("Single size", 1 + cap.fun)
    t = np.r_[-2, -1, 0, 1, np.linspace(cut, 2.0, 301), np.linspace(2.0, 4.0, 1001)]
    f = 5.30 * np.maximum(2 - t, 0.0) * (t > 1)
    v = linprog(
        np.r_[4320.0, np.ones(7)],
        A_ub=np.c_[np.full(len(t), -1.0), gang(-t / 4, 7, 16)],
        b_ub=-f - 0.00001,
        options={"primal_feasibility_tolerance": 1.0e-10},
    )
    assert v.success
    print("Mean price", v.x[0], sum(v.x[1:]))
    return [
        np.rint(row * E).astype(int).tolist() for row in (v.x, cap.x, a.value, b.value, c.value)
    ]


if __name__ == "__main__":
    Path("contacts.json").write_text(json.dumps(propose()) + "\n")
