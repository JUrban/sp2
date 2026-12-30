"""Numerical search for the angular price data. The checker uses only Python."""

from levels import *
import numpy as np
from scipy.optimize import linprog
from multiprocessing import Pool
import warnings, json

warnings.filterwarnings("ignore", message=".*threads.*")


def tryit(j, deg):
    d, ts, w, l, r, _ = j
    A = []
    for t in ts:
        for row in hom(d, t, l, r, deg):
            A.append([float(x) for x in row[1:]] + [-int(t == -2 and w is not None)])
    sol = linprog(
        [1] * deg + [w or 0],
        np.array(A),
        -np.ones(len(A)),
        options=dict(primal_feasibility_tolerance=1e-9, threads=1),
    )
    if sol.success:
        for slack in [1e-7, 1e-6, 1e-5]:
            c = np.rint(sol.x * (1 + slack) * SCALE).astype(np.int64).tolist()
            k = (sum(c[:-1]) + (w or 0) * c[-1]) // SCALE + 1
            try:
                check_one((*j[:-1], k), c)
            except AssertionError:
                continue
            return k, c


def leaf(j):
    d, _, _, l, r, k = j
    if l == r or d < 5:
        ds = [6, 10, 14]
    else:
        ds = [7, 10]
    C = [x for deg in ds if (x := tryit(j, deg))]
    if C:
        return min(C)


def split(j, f=0):
    x = leaf(j)
    if x:
        k, c = x
        if f >= 4 or j[3] == j[4] or (j[4] - j[3] <= Q(1, 25) and j[0] >= 6):
            return k, c
        cost = []
        for s in (j[3], j[4]):
            t = leaf((*j[:3], s, s, j[5]))
            if t:
                cost.append(t[0])
        if cost and k <= max(cost) * 1.01:
            return k, c
    assert f < 12, j
    e, h = (split(z, f + 1) for z in half_pieces(j))
    return max(e[0], h[0]), [e[1], h[1]]


def problem(t):
    S = [split(x) for x in pieces(*t, 0)]
    p = max(x[0] for x in S)
    print(*t, p, flush=True)
    return [p, [x[1] for x in S]]


if __name__ == "__main__":
    with Pool(14) as p:
        sol = p.map(problem, tests(), chunksize=1)
    Path("caps.json").write_text(json.dumps(sol, separators=(",", ":")) + "\n")
