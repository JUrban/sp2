"""Find a common test for a shifted sum and a sublattice exclusion."""

import numpy as np
from even_probe import lag
from scipy.optimize import linprog
from pathlib import Path
import json


def solve(d=19, margin=0.0002, output="far-regen.json"):
    ends = [0.8 * np.pi**2, 16.0]
    limit = 4 * d + 115
    sig = (-1.0) ** np.arange(d + 1)
    objective = sig * (np.pi / 2) ** 8 / 31.8 - 1

    def rows(i, t):
        x = lag(16, d, t)
        v = np.abs(x).max(axis=1)
        if i == 0:
            return sig * x / v[:, None], np.zeros(len(t))
        rhs = np.maximum(0, (19 - t) / 3)
        ok = rhs > 0
        rhs[ok] *= np.exp(t[ok] / 2) * 0.5 / v[ok]
        return -x / v[:, None], -rhs

    def grid(a):
        return np.r_[
            np.linspace(np.sqrt(a), np.sqrt(limit), d * 8) ** 2, np.geomspace(limit, 5000, 51)
        ]

    sets = [grid(ends[0]), np.r_[grid(ends[1]), np.linspace(16.0, 19.0, 71)]]
    for step in range(24):
        A, b = map(np.concatenate, zip(*(rows(i, t) for i, t in enumerate(sets))))
        res = linprog(
            objective,
            A_ub=A,
            b_ub=b - margin,
            bounds=(None, None),
            method="highs-ipm",
            options={
                "primal_feasibility_tolerance": 1e-10,
                "dual_feasibility_tolerance": 1e-10,
                "ipm_optimality_tolerance": 1e-11,
            },
        )
        if not res.success:
            raise RuntimeError(res.message)
        z = res.x
        ok = True
        for i, a in enumerate(ends):

            def values(x):
                A, b = rows(i, x**2)
                return A @ z - b

            t = np.linspace(np.sqrt(a), np.sqrt(limit), 100 * d)
            h = t[1] - t[0]
            y = values(t)
            q = t[1:-1][(y[1:-1] >= y[2:]) & (y[1:-1] >= y[:-2])]
            for j in range(10):
                s, m, r = values(np.r_[q - h, q, q + h]).reshape((3, -1))
                q += h * np.clip(0.5 * (s - r) / np.minimum(s + r - 2 * m, -1e-25), -1.0, 1.0)
                h *= 0.28
            cuts = q[values(q) > -margin * 0.5] ** 2
            if len(cuts):
                ok = False
                sets[i] = np.r_[sets[i], cuts]
        if ok:
            break
    print(d, margin, res.fun, step, ok)
    scale = 10**11
    Path(output).write_text(
        json.dumps(dict(scale=scale, z=[round(float(t) * scale) for t in z])) + "\n"
    )


if __name__ == "__main__":
    solve()
