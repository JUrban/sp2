"""Two finite numerical comparisons. Neither is used in the proof."""

import numpy as np
from scipy.optimize import linprog

from data import mass, mmax, mmin, q, spheres


def lag(t, n):
    a = [np.ones_like(t), 1 - t / 8]
    for j in range(1, n):
        a.append(((2 * j + 8 - t) * a[-1] - j * a[-2]) / (j + 8))
    return np.array(a).T


def solve(n, t=1.35, step=0.1):
    """Match radial polynomial-Gaussian identities on a grid, with the indicated bands."""
    base = np.arange(n + 1)
    a = 2 * np.pi / t
    b = 2 * np.pi * t
    z = np.arange(4 * a, 4 * n + 100, step)
    bands = np.r_[np.linspace(2.22410, 2.22494, 7), np.array(spheres[2:], float)]
    w = np.r_[0, bands * b, np.arange(9.5 * b + step, 4 * n + 100, step)]
    y = lag(z, n)
    f = lag(w, n) * (-1.0) ** base
    y /= np.max(abs(y), axis=1)[:, None]
    norm = np.max(abs(f), axis=1)
    f /= norm[:, None]
    e = np.r_[y, -f].T
    c = np.zeros(e.shape[1])
    c[len(z)] = -1.0
    ub = []
    j = 1
    for i in range(len(bands) - 6):
        row = np.zeros(len(c))
        h = 1 if i else 7
        ind = j + np.arange(h)
        row[len(z) + ind] = np.exp(w[ind] * 0.5) / norm[ind]
        for sign, ms in [
            (1, mmax if i == 0 else mass[i + 1] * 1.01),
            (-1, mmin if i == 0 else mass[i + 1] * 0.99),
        ]:
            row[len(z)] = -ms
            ub.append(sign * row.copy() / ms)
        j += h
    u = linprog(
        c,
        A_eq=e,
        b_eq=-np.ones(n + 1),
        A_ub=np.asarray(ub),
        b_ub=np.zeros(len(ub)),
        options={"primal_feasibility_tolerance": 1e-8},
    )
    assert u.success
    print("Pair test, degree", n, "number density %.10f" % (-u.fun / t**8), flush=True)


def angular():
    x = 1 - np.array(spheres, float) / (2 * float(q))
    z = [np.ones_like(x), x]
    for d in range(2, 73):
        z.append(((2 * d + 12) * x * z[-1] - (d - 1) * z[-2]) / (d + 13))
    u = linprog(np.ones(len(z) - 1), A_eq=np.array(z[1:]).T, b_eq=-z[0])
    assert u.success
    print("Single-radius test with twelve zeros, ceiling %.7f" % (1 + u.fun), flush=True)


if __name__ == "__main__":
    angular()
    for n in (20, 30, 40, 50, 60, 70):
        solve(n)
