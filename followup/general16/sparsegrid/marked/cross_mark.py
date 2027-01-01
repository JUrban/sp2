"""Reconstruct the T coefficients with independent coordinates, transport, and arithmetic."""

from fractions import Fraction
from pathlib import Path
import sys
import numpy as np

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent / "five"))
from replay import V, L, Model, Geometry, off, records, check


def markers(g, total):
    p = g.roots[2]
    u = V[p]
    check(u @ u == 16)
    q = np.flatnonzero((((V - u) ** 2).sum(1) == 8) & ((V * V).sum(1) == 16))
    check(len(q) == 960)
    with (root / "multipliers.txt").open() as stream:
        for index in (15, 17):
            j, z = map(int, next(stream).split())
            check(j == index and z >= 0)
            w = g.rep[off[2] + j]
            check(V[w] @ V[w] == 16 and V[w] @ u == 8)
            # Twice q.w is 8 minus |w-q|^2, using ordinary coordinates.
            dist = ((V[w] - V[q]) ** 2).sum(1)
            check((dist % 4 == 0).all())
            columns = np.r_[w, p, q]
            lab = g.labels(columns, np.full_like(columns, w))
            weights = np.r_[24, -24, dist // 4 - 8]
            np.add.at(total, g.C[lab], z * weights.astype(object))
            print("Cap", j, "number of sites", len(q), "multiplier", z, flush=True)


def verify():
    model = Model()
    with (root / "certificate.txt").open() as stream:
        blocks = records(stream, model)
    with (root.parent / "five" / "cells.txt").open() as stream:
        g = Geometry(stream, model)
    total = np.zeros(model.count + 2 * L + 1, dtype=object)
    total[: model.count] = model.coeff[: model.count]
    check(not model.coeff[model.count : -1].any())
    vacancy = sum(g.add(i, blocks, total) for i in [3, 4])
    markers(g, total)
    error = sum(max(0, x) for x in total[1:-1])
    upper = total[0] + error
    print("Constant", total[0], "positive coefficients", int((total[1:-1] > 0).sum()))
    print("Error", error, "upper", upper)
    print("Vacancy", vacancy)
    check(vacancy > 0 and upper < 0)
    ratio = Fraction(256 * vacancy, vacancy - upper)
    print("Relative density", ratio, "=", float(ratio))
    check(ratio < Fraction(1029653, 1000000))
    print("Cross-check passed")


if __name__ == "__main__":
    verify()
