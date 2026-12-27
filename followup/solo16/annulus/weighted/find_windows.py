"""Univariate grid search for angle windows. Separate rigorous sign checks are required."""

import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from find_combined import gang

# Bounds for x=4*(negative cosine), scaled by 10000.
windows = [(10000, 19710), (10050, 19800), (10100, 19900), (10165, 20000), (10050, 19950)]


def generate():
    data = []
    for b, a in windows:
        t = np.unique(
            np.r_[
                -2,
                -1,
                0,
                np.linspace(1, b / 1e4, 501),
                np.linspace(a / 1e4, 2.0, 501),
                np.linspace(2.0, 4.0, 601),
            ]
        )
        v = np.maximum(0, np.minimum(np.minimum((2 - t) * 5.30, (t - 1) * 2.6), 1))
        Z = gang(-t / 4, 7)
        Z[:, 0] = -1
        opt = linprog(
            np.r_[4349, np.ones(7)],
            A_ub=Z,
            b_ub=-v / v.max(),
            options={"primal_feasibility_tolerance": 1.0e-10},
        )
        assert opt.success
        c = np.rint(opt.x * v.max() * 1e6).astype(int).tolist()
        c[0] += 20
        print(b, a, c, (4320 * c[0] + sum(c[1:])) / 1e6)
        data.append(c)
    Path("windows.json").write_text(json.dumps(data) + "\n")


if __name__ == "__main__":
    generate()
