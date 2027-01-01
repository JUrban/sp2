"""What price for a missing period?"""

from sos import tables, norm, program
from math import comb


def fake(R):
    D, out = tables(R)
    prob, V, S = program(D, out)
    obj = prob.solve(solver="CLARABEL", max_threads=1)
    lam = prob.constraints[0].dual_value
    y = prob.constraints[1].dual_value
    print(R, obj, lam)
    a = {d: float(v) for d, v in zip(D[-len(y) :], y / lam)}
    a[D[0]] = 1
    return a, D


def size(i):
    r, s = i
    return comb(8, s) * 256 if r < 0 else comb(8, s) * comb(8 - s, r) * 2 ** (r + s)


def dump(a, D):
    for d in D:
        i, j = d
        n = sum(map(norm, d))
        if n > 15:
            continue
        X = a.get(d, 0)
        if X < 1e-6:
            continue
        print(n, d, round(X, 7), round(X * size(i) * size(j) * (2 - (i == j)), 6), flush=True)


if __name__ == "__main__":
    import sys

    for v in sys.argv[1:]:
        dump(*fake(int(v)))
