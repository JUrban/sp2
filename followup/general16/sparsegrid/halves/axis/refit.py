"""Optional numerical refit of the projected witnesses. Run from ../one/."""

import sys
import lzma
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

# Use the coordinate generator of the previous projected check.
base = Path(__file__).resolve().parent
sys.path.insert(0, str(base.parent / "one"))
from find import rp, xp, legal, matrices


def rows(P, y, charts):
    # A first moment needs the forced sign from an incident root.
    A, D, U = matrices(P, y, charts, h=False, b=True)
    count = (rp[U // 32][:, P] == 2).sum(axis=1)
    ix = (U % 32 == 0) | (count == 1)
    # Search used half the extra price which was subsequently proved.
    z = rp[charts][:, P]
    full = np.max(z.reshape(-1, 16, len(P)), axis=1).repeat(16, axis=0) == 2
    ci, t = np.where((z == 0) & full)
    u = charts[ci]
    seen = xp[u][:, y] == 2
    extra = legal.T[P[t]][:, y] == -4
    cost = 16 - 8 * np.sum(rp[u][:, P] == 2, axis=1)
    row = seen * (1 + 0.5 * extra)
    j = (2 * row.sum(axis=1) > cost) & (np.sum(seen & extra, axis=1) > 0) & (cost == 16)
    return np.vstack([A[ix], row[j]]), np.r_[D[ix], cost[j]], np.r_[U[ix], 32 * u[j] + 15 + t[j]]


def fit(p):
    P = np.array(p)
    y = np.where(np.all(np.isin(legal[:, P], [2, -2, -4, -6]), axis=1))[0]
    target = 256 - 16 * len(P)
    order = np.argsort((rp[:, P] == 1).reshape(15, -1).sum(axis=1), kind="stable")
    for k in [4, 7, 15]:
        charts = (16 * order[:k, None] + np.arange(16)).ravel()
        A, D, U = rows(P, y, charts)
        q = linprog(
            -np.ones(len(y)),
            A,
            D,
            bounds=(0, 2),
            options={"threads": 1, "time_limit": 30},
            method="highs-ipm" if len(y) > 500 else "highs-ds",
        )
        if q.fun is None or -q.fun >= target + 0.999999:
            continue
        z = np.flatnonzero((-q.ineqlin.marginals) > 1e-8)
        for scale in [24, 120, 840, 5040, 100000, 10000000]:
            w = np.ceil(-scale * q.ineqlin.marginals[z] - 1e-7).astype(np.int64)
            upper = int(
                2 * D[z] @ w + 2 * np.maximum(2 * scale - w @ (2 * A[z]).astype(np.int64), 0).sum()
            )
            if upper < (target + 1) * scale * 2:
                return [len(P), *p, scale, len(z), *np.column_stack([U[z], w]).ravel()]
    raise ArithmeticError(p)


if __name__ == "__main__":
    with lzma.open(base / "witness.xz", "rt") as source:
        for i, line in enumerate(source):
            a = line.split()
            p = list(map(int, a[1 : 1 + int(a[0])]))
            print(*fit(p))
            if i % 200 == 0:
                print("case", i, file=sys.stderr)
