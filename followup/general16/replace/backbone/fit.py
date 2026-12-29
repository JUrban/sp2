"""Optional reproduction of rows.json with SciPy.

Search using floating point, recover small rational weights, and
validate all of them using the exact checker before writing output.
"""

from fractions import Fraction
from math import lcm
import json
import numpy as np
from scipy.optimize import linprog
from check import GEN, MASKS, BITS, FULL, BASIS, perm, orbit, signs, rows, verify

ID = tuple(BITS)


def compose(f, g):
    return tuple(f[i] for i in g)


def stabilizer(mask):
    # For every image of the mask keep a permutation taking the original to it.
    maps = {mask: ID}
    queue = [mask]
    found = set()
    for i in queue:
        for g in GEN:
            j = perm(i, g)
            p = compose(g, maps[i])
            if j not in maps:
                maps[j] = p
                queue.append(j)
            else:
                found.add(compose(tuple(maps[j].index(x) for x in BITS), p))
    gens = []
    group = {ID}
    for g in sorted(found):
        if g in group:
            continue
        gens.append(g)
        queue = [ID]
        group = {ID}
        for h in queue:
            for a in gens:
                x = compose(h, a)
                if x not in group:
                    group.add(x)
                    queue.append(x)
    return gens


def fit(mask):
    gens = stabilizer(mask)
    covered = set()
    A = np.asarray(rows(mask))
    certs = []
    for m in range(FULL + 1):
        if m in covered:
            continue
        covered.update(orbit(m, gens, BASIS))
        result = linprog(
            -np.array(signs(m)), A_ub=A, b_ub=np.ones(len(A)), bounds=(None, None), method="highs"
        )
        if not result.success:
            raise ArithmeticError(mask, m, result.message)
        terms = [
            (j, Fraction(-float(p)).limit_denominator(10**6))
            for j, p in enumerate(result.ineqlin.marginals)
            if p < -1e-8
        ]
        d = lcm(*(x.denominator for _, x in terms))
        certs.append([m, d, [[j, int(d * x)] for j, x in terms]])
    result = [gens, certs]
    verify(mask, result)
    return result


if __name__ == "__main__":
    out = {m: fit(m) for m in MASKS}
    with open("rows.json", "w") as stream:
        json.dump(out, stream, separators=(",", ":"))
        stream.write("\n")
