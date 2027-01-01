"""Numerical search for the multipliers. Not used for verification."""

import numpy as np
from scipy.optimize import linprog
from proof import N, rows, budgets, projection


def solve(w, R, g, t):
    choices = [
        (x, float(c), list(map(float, u))) for x, c, u in rows(w, R, g, t) if g < 16 or x[1] < 180
    ]
    A = np.array([i[2] for i in choices]).T
    c = np.array([i[1] for i in choices])
    result = linprog(c, A, list(map(float, budgets(w, R))), np.ones((1, len(c))), [N])
    if not result.success:
        print(result.message)
        return
    print("case", w, R, g, t, "lower estimate", (result.fun - t * float(projection(g))) / 680)
    print("site", result.eqlin.marginals[0], "prices", -result.ineqlin.marginals)
    print(
        "active",
        [(choices[i][0], round(float(result.x[i]), 4)) for i in np.flatnonzero(result.x > 1.0e-5)],
    )


if __name__ == "__main__":
    for job in [(256, 21, 5, 2), (128, 63, 7, 10), (256, 14, 16, 0), (128, 45, 16, 0)]:
        solve(*job)
