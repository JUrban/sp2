"""Optional search for translated gauge weights. See physical.py for verification."""

import sys
import json
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from physical import config, h_coeff, bins, allowance, ctx
from common import source


def search(name, cache=False):
    N, T = config[name]
    if cache:
        x, v = np.load("/tmp/" + name + ".npy").T
    else:
        x, v = np.array([(i, float(x.upper())) for i, x in bins(name, N, T)]).T
    J = np.arange(1, (T + 1) * 25, 1)
    # J/25 real radii
    ds = x[:, None]
    l = J[None, :] / 25
    d = ds / N
    u = d + 1 / N

    def t(s):
        return (s * s + l * l - 2) / (2 * np.maximum(s, 1 / N) * l)

    z = np.maximum(t(u), t(d))
    y = np.clip(1 - z, 0, 1)
    H = np.polynomial.polynomial.polyval(y, np.array(h_coeff(), float)) * y**8.5
    H = np.where(z < 0, np.maximum(-z, 1.519 / 15 - z / 2), H)
    M = d * l * H
    M = np.column_stack([x < N, np.maximum(1 - u[:, 0] ** 2 / 2, 0), M])
    radii = np.r_[-1, 0, J]
    scale = M.max(axis=1)
    assert np.min(scale) > 0
    M /= scale[:, None]
    factor = float(allowance(name))
    rhs = np.maximum(3e-7, v / (scale * factor))
    ret = linprog(
        np.ones(len(radii)),
        A_ub=-csr_matrix(M),
        b_ub=-rhs,
        method="highs-ds",
        options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9},
    )
    assert ret.success, ret.message
    print(
        name,
        "total",
        ret.fun * factor,
        "budget",
        factor,
        "used",
        ret.fun,
        "number",
        np.sum(ret.x > 0),
    )
    coeff = np.maximum(ret.x, 0)
    under = rhs * 1.001 - M @ coeff
    if np.max(under / rhs) > 1e-2:
        print("repair", np.max(under / rhs))
    np.add.at(coeff, np.argmax(M, axis=1), np.maximum(rhs - M @ coeff, 0))
    weights = coeff * factor * 1.003
    print(name, "total with margin", weights.sum(), "residual", np.min(M @ coeff * 1.003 - rhs))
    return {str(k): format(w, ".14g") for k, w in zip(radii, weights) if w > 0}


if __name__ == "__main__":
    ctx.prec = 620
    results = {name: search(name, "--cache" in sys.argv) for name in config}
    (source / "weights.json").write_text(json.dumps(results, indent=2) + "\n")
