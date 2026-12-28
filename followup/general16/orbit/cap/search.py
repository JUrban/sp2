"""Find a dual bound and export integer factors. Use check.py for verification."""

import sys, json
import numpy as np
import cvxpy as cp
from patterns import all_patterns
from matrices import labels, kernel, diag


def build(rows):
    slots = labels()
    pos = {h: {p: i for i, p in enumerate(z)} for h, z in slots.items()}
    blocks = {h: np.zeros((len(z), len(z), len(rows))) for h, z in slots.items()}
    for k, row in enumerate(rows):
        for (h, p, q), x in kernel(*row).items():
            blocks[h][pos[h][p], pos[h][q], k] = x
    return blocks


def solve(rows, dest):
    blocks = build(rows)
    print("Pair variables", len(rows), "blocks", len(blocks))
    x = cp.Variable(len(rows), nonneg=True)
    eq = {}
    scale = {}
    for h, A in blocks.items():
        n = len(A)
        g = np.diag(A[:, :, :6].sum(2)) ** -0.5
        scale[h] = g
        A = (A + A.transpose(1, 0, 2)) * 0.5 * g[:, None, None] * g[None, :, None]
        eq[h] = cp.reshape(A.reshape(n * n, -1) @ x, (n, n), order="C") >> 0
    prob = cp.Problem(cp.Maximize(cp.sum(x)), list(eq.values()) + [cp.sum(x[:6]) == 1])
    val = prob.solve(solver="CLARABEL", tol_gap_abs=1.0e-6, tol_gap_rel=1.0e-7, max_threads=1)
    print("Estimate", val, prob.status)
    print("Type counts in relaxation", x.value[:6] * val)
    dump = []
    for h, c in eq.items():
        v, A = np.linalg.eigh(c.dual_value)
        R = np.sqrt(np.maximum(0, v))[:, None] * A.T * scale[h][None, :]
        dump.append([list(h), [[round(float(y) * 10**14) for y in row] for row in R]])
    with open(dest, "w") as f:
        json.dump(dump, f, separators=(",", ":"))
        f.write("\n")


if __name__ == "__main__":
    solve(diag + all_patterns(), sys.argv[1])
