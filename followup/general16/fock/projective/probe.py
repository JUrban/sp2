"""Numerical pair and signed projection tests, external scale and fixed assignment."""

import os, sys
import cvxpy as cp
from data import measures, np
from scipy.special import hyp0f1


def scatter(x, m, quant):
    j = np.rint(x / quant).astype(int)
    s = np.bincount(j, weights=m)
    c = np.bincount(j, weights=m * x)
    use = s > 1e-10
    return c[use] / s[use], s[use]


def prepare(name, a):
    x, m, rho = measures(name)
    if name in ["tapered", "tier"]:
        x, m = scatter(x, m, float(os.getenv("QUANT", ".01")))
        rho *= float(os.getenv("FACTOR", "0.99992"))
    # Remove nodes having no mass.
    return x[m > 0], m[m > 0], rho


def fit(name, a, degree, kind=""):
    x, m, rho = prepare(name, a)
    p = a**8 / rho
    if p >= 1:
        return
    t = np.pi * a * x
    v = cp.Variable(len(x))
    z = cp.Variable(len(x))
    u = z @ np.sqrt(p * m * np.exp(-t))
    frac = p + u
    cons = [cp.sum(v) <= 1 - p, cp.square(z) <= v, v @ t == 8]
    if "a" in kind:
        cons.append(cp.sum(v) == 1 - p)
    if "f" in kind:
        s = np.r_[np.geomspace(0.008, 0.44, 9), np.arange(0.5, 8.0, 0.1), np.arange(8.0, 25.0, 0.3)]
        F = (1 - hyp0f1(8, -np.outer(s, t))) / s[:, None]
        cons.append(F @ v <= -np.expm1(-s) / s)
    alpha, beta = np.ones_like(t), 1 - t / 8.0
    lag = np.sqrt(p * m * np.exp(-t))
    if degree:
        T = []
        for j in range(1, degree + 1):
            T.append(beta * lag)
            alpha, beta = beta, ((2 * j + 8 - t) * beta - j * alpha) / (j + 8)
        T = np.array(T)
        h = p + T @ z
        cons.extend([h >= 0, h <= 1])
    prob = cp.Problem(cp.Maximize(frac), cons)
    ans = prob.solve(
        solver="CLARABEL", max_iter=150, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9
    )
    A = p + np.sqrt((1 - p) * (p * m @ np.exp(-t)))
    if ans is None:
        print(name, a, kind, degree, prob.status, A)
        return
    print(
        name,
        a,
        kind,
        degree,
        "%+.8f %+.8f d=%.3g e=%.4g gap=%.6g"
        % (
            A - 1,
            ans - 1,
            A - ans,
            max([np.max(c.violation()) for c in cons]),
            1 - p - v.value.sum(),
        ),
        prob.status,
        flush=True,
    )
    return ans


if __name__ == "__main__":
    for name in sys.argv[1:]:
        for deg in [int(i) for i in os.getenv("DEG", "0,8,24").split(",")]:
            for a in map(float, os.getenv("SCALES", ".28,.33,.4,.45,.5,.55,.6,.65,.7").split(",")):
                fit(name, a, deg, os.getenv("KIND", "f"))
