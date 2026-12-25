"""Refine a spherical polynomial with a margin on equilibrated angular rows."""

from fractions import Fraction

import highspy
import numpy as np
from flint import ctx

from discovery import compact


def refine(n, seed, weight=1.0, reserve=1e-8):
    """Fit the Gegenbauer coefficients and validate the rounded polynomial."""
    optimizer = compact.optimizer
    c = np.r_[np.array(list(map(float, seed))), np.zeros(7)]
    degree = len(c) - 1
    _, derivative, curvature = optimizer.slope(n, c)
    scales = np.maximum.accumulate(c)[1:]
    objective = scales * (1 / c.sum() + weight * derivative[1:] / curvature)
    degrees = np.arange(degree, dtype=np.int32)
    solver = highspy.Highs()
    for name, value in {
        "output_flag": False, "threads": 1, "presolve": "on", "solver": "simplex",
        "small_matrix_value": 1e-12, "dual_feasibility_tolerance": 1e-10,
        "primal_feasibility_tolerance": 1e-10,
    }.items():
        solver.setOptionValue(name, value)
    solver.addVars(degree, np.zeros(degree), np.full(degree, 8.0))
    solver.changeColsCost(degree, degrees, objective)

    points = np.linspace(-1, 0.5, 2001)
    for _ in range(12):
        rows = optimizer.geg(n, degree, points)[:, 1:] * scales
        scale = np.maximum(1, np.max(abs(rows), axis=1))
        m = len(points)
        solver.addRows(
            m, np.full(m, -np.inf), -1 / scale - reserve, m * degree,
            np.arange(0, m * degree, degree, dtype=np.int32),
            np.tile(degrees, m), (rows / scale[:, None]).ravel(),
        )
        solver.run()
        if solver.getModelStatus() != highspy.HighsModelStatus.kOptimal:
            raise ValueError(solver.getModelStatus())
        candidate = np.r_[1.0, np.maximum(0, solver.getSolution().col_value) * scales]
        exact = [compact.base.rational(Fraction(v)) for v in candidate]
        bad = compact.discover.maxima(n, exact)
        if not bad:
            ctx.prec = max(256, n + 96)
            compact.base.angular(n, exact)
            return exact
        points = np.array([t for t, _ in bad])
    raise ValueError("Angular exchange iteration limit")
