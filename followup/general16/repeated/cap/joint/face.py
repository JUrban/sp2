"""Add rows near a degenerate contact triangle and at the moving edge of the projection."""

from solve import fixed
from model import Model
import os, sys
import numpy as np

if __name__ == "__main__":
    m, d, n = sys.argv[1:]
    M = Model(tuple(map(int, m.split(","))), int(d))
    dat = np.load(os.environ["START"])
    t, T = dat["t"], dat["T"]
    rows = [(-4.0, -1.0, 1.0 - 1.0e-5), (-4.0, -1.0, 0.9999), (-4.0, -1.0, 0.999)]
    rows.extend((x, -2.0, 0.0) for x in np.linspace(-3.06, -3.02, 13))
    ext = float(os.getenv("EXTEND", ".001"))
    rows.extend(
        ((y - np.sqrt(48 - 3 * y * y)) / 2 - ext, y, 2.0) for y in np.linspace(0.59, 0.83, 62)
    )
    rows.extend(
        (x, y, 2.0)
        for x in np.linspace(-3.052, -3.0, 11)
        for y in np.linspace(0.68, 0.75, 12)
        if x * x - x * y + y * y <= 12 + 5 * ext
    )
    if os.getenv("ROWS"):
        rows.extend(np.load(os.environ["ROWS"]).tolist())
    W = np.unique(np.r_[T, np.asarray(rows)], axis=0)
    fixed(M, t, W)
