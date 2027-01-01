"""Even periods on H^2. The frequency side of the finite distance LP."""

from itertools import combinations_with_replacement
from functools import lru_cache
import numpy as np
from math import cos, pi


def words(h):
    for v in combinations_with_replacement(range(h + 1), 8):
        yield tuple(v.count(i) for i in range(h + 1))


@lru_cache(None)
def transform(k, layers=True, fold=True):
    assert k % 2 == 0 and k >= 4
    h = k // 2
    I = list(words(h))
    J = list(words(h - 1)) if layers else []

    def d(x, f):
        q = sum(a * (2 * i + f) ** 2 for i, a in enumerate(x))
        assert not q % 4
        return q // 4

    D = [
        (min(d(x, f), d(x[::-1], f)) if fold else d(x, f), f, x)
        for f, X in enumerate([I, J])
        for x in X
        if not fold or x >= x[::-1]
    ]
    D.sort()
    lam = []
    T = []
    for a in I:
        if fold and sum(a[1::2]) % 2:
            continue
        row = []
        for f, X in enumerate((I, J)):
            if X == []:
                continue
            co = {(0,) * (h + 1 - f): 1.0}
            for t, r in enumerate(a):
                for _ in range(r):
                    b = [
                        (1 if not f and j in [0, h] else 2) * cos(pi * t * (2 * j + f) / k)
                        for j in range(h + 1 - f)
                    ]
                    nc = {}
                    for y, v in co.items():
                        for j, s in enumerate(b):
                            z = (*y[:j], y[j] + 1, *y[j + 1 :])
                            nc[z] = nc.get(z, 0) + v * s
                    co = nc
            row.append(co)
        for e in [1, -1] if (layers and not a[-1]) else [1]:
            lam.append((a, e))
            T.append(
                [row[f][x] * (e if f else 1) / (2 if fold and x == x[::-1] else 1) for q, f, x in D]
            )
    F = np.array(T)
    if k in [4, 6] and fold:
        assert np.max(abs(F - np.rint(F))) < 1.0e-6
        F = np.rint(F)
    assert len(D) == len(lam)
    assert F[0].sum() == k**8 * (2 if layers else 1) / (2 if fold else 1)
    G = (F / F[0]) @ F.T
    assert np.max(np.abs(G - np.diag(np.diag(G)))) < 1.0e-5
    return F / F[0], np.array([q for q, f, x in D]), D, lam


def symmetric(k, fold=True):
    L, q, D, lam = transform(k, True, fold)
    i, j = np.triu_indices(len(q))
    s = np.argsort(q[i] + q[j], kind="stable")
    a, b = i[s], j[s]

    def cuts(x):
        x = np.asarray(x)
        return (
            L[i[None, :], a[x, None]] * L[j[None, :], b[x, None]]
            + L[j[None, :], a[x, None]] * L[i[None, :], b[x, None]]
        ) * 0.5

    def evalp(p):
        P = np.zeros_like(L)
        P[i, j] = p
        return (L.T @ ((P + P.T) / 2) @ L)[a, b]

    return (
        cuts,
        evalp,
        [(D[u], D[v]) for u, v in zip(a, b)],
        [(lam[u], lam[v]) for u, v in zip(i, j)],
    )


def run(k, basename, fold=True, steps=80, chunk=32):
    cuts, evalp, D, lam = symmetric(k, fold)
    n = len(lam)
    import highspy as hi

    h = hi.Highs()
    h.setOptionValue("threads", 1)
    h.setOptionValue("output_flag", False)
    h.setOptionValue("primal_feasibility_tolerance", 1.0e-9)
    h.setOptionValue("dual_feasibility_tolerance", 1.0e-9)
    h.setOptionValue("simplex_strategy", 1)
    h.setOptionValue("solver", "simplex")
    h.addVars(n, np.zeros(n), np.ones(n))
    h.changeColCost(0, -64)
    fixed = np.array([i for i, (a, b) in enumerate(D) if a[0] + b[0] < 4])
    assert len(fixed) == 8
    print(k, n, len(fixed), flush=True)
    used = []

    def add(ix, short=False):
        for i, row in zip(ix, cuts(ix)):
            idx = np.where(abs(row) > 1.0e-10)[0]
            s = 16.0
            h.addRow(
                s if i == 0 else 0.0,
                (s if i == 0 else 0.0) if short else hi.kHighsInf,
                len(idx),
                idx,
                (s * row[idx]),
            )
            used.append(i)

    add(fixed, True)
    for it in range(steps):
        h.run()
        assert h.getModelStatus() == hi.HighsModelStatus.kOptimal, h.getModelStatus()
        p = np.array(h.getSolution().col_value)
        vals = evalp(p)
        print(
            it,
            len(used),
            h.getInfo().simplex_iteration_count,
            64 * p[0],
            (p > 1.0e-9).sum(),
            np.min(vals),
            np.count_nonzero(vals < -1.0e-9),
            flush=True,
        )
        np.savez(basename, p=p, indices=used, multipliers=h.getSolution().row_dual)
        vals[used] = 1.0
        ix = np.argsort(vals)[:chunk]
        ix = ix[vals[ix] < -1.0e-9]
        if len(ix) == 0:
            break
        add(ix)


if __name__ == "__main__":
    import os, sys

    run(int(sys.argv[1]), os.getenv("WD", "finite"), len(sys.argv) == 2)
