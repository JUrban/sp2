"""Numerical search for the spherical inequalities, with exact checks before export."""

import json
import numpy as np
from scipy.optimize import linprog
from profiles import SCALE, check_one, half_pieces, hom, pieces, tests


def attempt(piece, m):
    d, ts, cap, l, r, K = piece
    A = []
    for t in ts:
        for row in hom(d, t, l, r, m):
            A.append([float(x) for x in row[1:]] + [-int(t == -2 and cap is not None)])
    result = linprog(
        [1] * m + [cap or 0],
        np.array(A),
        -np.ones(len(A)),
        options=dict(primal_feasibility_tolerance=1e-9),
    )
    if result.success and result.fun < K:
        for slack in (1e-7, 1e-6, 1e-5):
            coeff = np.rint(result.x * (1 + slack) * SCALE).astype(np.int64).tolist()
            try:
                check_one(piece, coeff)
            except AssertionError:
                continue
            return coeff


def generate(piece, depth=0):
    for m in [6, 10, 14]:
        sol = attempt(piece, m)
        if sol is not None:
            return sol
    if depth >= 13 or piece[3] == piece[4]:
        print("FAIL", piece, flush=True)
        return None
    return [generate(x, depth + 1) for x in half_pieces(piece)]


def run(test):
    q = [generate(piece) for piece in pieces(*test)]
    print(*test, len(q), "FAILED" if "null" in json.dumps(q) else "ok", flush=True)
    return q


if __name__ == "__main__":
    from multiprocessing import Pool

    with Pool(10) as pool:
        cert = pool.map(run, list(tests()), chunksize=1)
    if "null" not in json.dumps(cert):
        with open("cert.json", "w") as f:
            json.dump(cert, f, separators=(",", ":"))
            f.write("\n")
