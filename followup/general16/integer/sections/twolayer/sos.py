"""Sums of squares for all frequencies at once. No external transform tables."""

from math import comb
from functools import lru_cache
from collections import Counter
import numpy as np
from itertools import product

HALF = 9


def weight(i):
    return 2 if i == HALF else i


def norm(d):
    u, v = d
    return 2 + 2 * v if u == -1 else u + 4 * v


def signed_block(s, j):
    types = [r for r in range(9) if s + j <= r <= 8 - j]
    if j == 0:
        types.append(HALF)
    return types


@lru_cache(None)
def transform(s, j, a, b):
    # (s signs, j differences). r,t occupied coordinates in the two terms.
    r, t = min(a, 8), min(b, 8)
    u, v = r - s - j, t - s - j
    m = 8 - s - 2 * j

    def support(w):
        if not (0 <= w <= min(u, v) and u + v <= m + w):
            return 0
        return comb(m, u) * comb(u, w) * comb(m - u, v - w)

    C = Counter()
    for l in range(s, min(r, t) + 1):
        # Intersection l including s signs and j - k pair overlaps.
        N = 2**j * sum((-1) ** k * comb(j, k) * support(l - s - j + k) for k in range(j + 1))
        if not N:
            continue
        for h in range(l + 1):
            # h sign differences on l common places
            Q = sum((-1) ** k * comb(s, k) * comb(l - s, h - k) for k in range(h + 1))
            if a == b == HALF:
                d = h, 0
            elif HALF in (a, b):
                d = -1, h
            else:
                d = r + t - 2 * l, h
            C[d] += N * Q * 2 ** (r + t - l)
    return {d: v for d, v in C.items() if v}


@lru_cache(None)
def single():
    return {(s, j): signed_block(s, j) for s in range(9) for j in range((8 - s) // 2 + 1)}


def tables(R=3, atoms=None):
    if atoms is None:
        atoms = [(a, b) for a, b in product(range(10), repeat=2) if weight(a) + weight(b) <= R]
    out = {}
    D = set()
    for alpha, X in single().items():
        for beta, Y in single().items():
            if alpha > beta:
                continue
            base = [(x, y) for x, y in product(X, Y) if (x, y) in atoms]
            if not base:
                continue
            T = {}
            for i, (x, y) in enumerate(base):
                for j, (r, t) in enumerate(base):
                    if i > j:
                        continue
                    hx = transform(*alpha, x, r)
                    hy = transform(*beta, y, t)
                    for a, m in hx.items():
                        for b, n in hy.items():
                            d = tuple(sorted((a, b)))
                            if d not in T:
                                T[d] = np.zeros((len(base), len(base)), dtype=np.int64)
                            T[d][i, j] += m * n
                            T[d][j, i] = T[d][i, j]
            d0 = ((0, 0), (0, 0))
            C = T[d0]
            assert np.all(np.diag(C) > 0) and np.count_nonzero(C) == len(base)
            if alpha != d0[0] or beta != d0[1]:
                assert not np.any(sum(T.values()))
            out[alpha, beta] = base, T
            D.update(T)
    outD = sorted(D, key=lambda d: (sum(map(norm, d)), d))
    return outD, out


def program(D, out):
    import cvxpy as cp

    S = np.zeros(len(D))
    variables = {}
    I = {d: i for i, d in enumerate(D)}
    n = 0
    for ab, (base, T) in out.items():
        z = len(base)
        n += z**2
        V = cp.Variable((z, z), PSD=True)
        a = np.sqrt(np.diag(T[D[0]]))
        W = np.zeros((len(D), z * z))
        for d, U in T.items():
            W[I[d]] = (U / np.outer(a, a)).ravel()
        S = S + W @ cp.vec(V, order="C")
        variables[ab] = V
    h = sum(sum(map(norm, d)) < 4 for d in D)
    print(
        "blocks",
        len(out),
        "max",
        max(len(u) for u, T in out.values()),
        "size",
        n,
        "orbits",
        len(D),
        "short",
        h,
        flush=True,
    )
    return cp.Problem(cp.Maximize(cp.sum(S)), [S[0] == 1, S[h:] <= 0]), variables, S


def solve(R, solver="CLARABEL", atoms=None, save=None):
    D, out = tables(R, atoms)
    prog, V, S = program(D, out)
    if solver == "CLARABEL":
        opts = dict(tol_gap_abs=1e-8, tol_gap_rel=1e-10, tol_feas=1e-9, max_iter=150, max_threads=1)
    else:
        opts = {}
    print(R, prog.solve(solver=solver, **opts), prog.status, flush=True)
    if prog.value is None:
        return
    for d, w in zip(D, S.value):
        if abs(w) > 1e-4:
            print(d, round(w, 7))
    print("minimum", min(np.linalg.eigvalsh(v.value).min() for v in V.values()))
    if save:
        np.savez(save, **{str(k): x.value for k, x in V.items()})
    return V


if __name__ == "__main__":
    import sys

    for x in sys.argv[1:]:
        solve(int(x))
