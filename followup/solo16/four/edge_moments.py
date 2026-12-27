"""Sampled two- and four-center moment relaxation for the short-shell rule. No proof."""

import numpy as np
from itertools import permutations, product, combinations, combinations_with_replacement
from math import sqrt, pi
from functools import lru_cache
import sys
import cvxpy as cp
from scipy import sparse
from time import time
from shellmix import gang

edges = list(combinations(range(4), 2))
renum = [
    tuple(edges.index(tuple(sorted((P[i], P[j])))) for i, j in edges)
    for P in permutations(range(4))
]


@lru_cache(None)
def label(z):
    return min(tuple(z[i] for i in perm) for perm in renum)


def tri(a, b, c):
    return tuple(sorted([a, b, c]))


def prod2(a, b, c):
    return (a + b - c) / (2 * sqrt(a * b))


def tetra(main=2, mesh=2, k=20, h=10, beta=41.599, extra=1, pr=0):
    t0 = time()
    short = list(range(4, 4 + 2 * main, 2))
    sizes = {4: 4320, 6: 61440, 8: 522720, 10: 2211840}
    W = np.array([sizes[x] for x in short], float)
    fx = cp.Variable(main, nonneg=True)
    X = cp.multiply(W, fx)
    diff = list(np.arange(10, 4 * max(short) + 0.1 / mesh, 1 / mesh))
    distances = sorted(set([4, 6, 8] + diff))
    triangles = {}
    tscale = []
    for a, b in combinations_with_replacement(short, 2):
        for c in distances:
            u = tri(a, b, c)
            if u in triangles:
                continue
            x = prod2(a, b, c)
            if abs(x) > 1 + 1e-8:
                continue
            triangles[u] = len(triangles)
            sc = sizes[a] * sizes[b] * 1.53 / sqrt(a * b) * max(0.0, 1 - x * x) ** 6.5
            tscale.append(max(sqrt(sizes[a] * sizes[b]), sc / (2 * mesh if c > max(short) else 1)))
    T = cp.Variable(len(triangles), nonneg=True)
    Y = cp.multiply(np.array(tscale), T)
    C = []

    links = []
    for i, a in enumerate(short):
        for j, b in enumerate(short):
            for c in distances:
                l = tri(a, b, c)
                if l not in triangles:
                    continue
                u = prod2(a, b, c)
                idx = triangles[l]
                if c == 4 * a and a == b:
                    C.append(Y[idx] / sizes[a] <= fx[i])
                links.append((i * main + j, idx, u, 1 / sqrt(sizes[a] * sizes[b])))
    ii, jj, x, scale = map(np.array, zip(*links))
    Z = gang(x, k, 16)
    for j in range(k + 1):
        r = sparse.csr_matrix((Z[:, j] * scale, (ii, jj)), shape=(main * main, len(triangles))) @ Y
        R = cp.reshape(r, (main, main), order="C") + cp.diag(fx)
        if not j:
            R = cp.multiply(1 / np.sqrt(np.outer(W, W)), R)
            v = cp.reshape(fx, (main, 1), order="C")
            R = cp.bmat([[np.ones((1, 1)), v.T], [v, R]])
        C.append(R >> 0)
    quads = {}
    qscale = []
    marks = []
    for a in short if extra == 0 else distances:
        if h < 0:
            break
        types = []
        sizes0 = []
        out = list(product(short, repeat=2))
        if a == 4 and extra >= 2:
            out += [(4, f) for f in distances if f > max(short) and f < 16]
            if extra >= 3:
                out += [(f, 4) for f in distances if f > max(short) and f < 16]
        for b, c in out:
            t = tri(a, b, c)
            if t not in triangles:
                continue
            x = (a + b - c) / (2 * sqrt(a))
            s = b - x * x
            if s < 1.0e-8:
                continue
            j = triangles[t]
            types.append((b, c, x, s, j))
            sizes0.append(tscale[j])
        m = len(types)
        if m == 0:
            continue
        marks1 = []
        for i, (b, c, x, s, ti) in enumerate(types):
            for j, (d, e, y, t, tj) in enumerate(types):
                tail = (
                    distances
                    if max(b, c, d, e) <= max(short) or (b == 4 and d == 4 or c == 4 and e == 4)
                    else distances + [v for v in np.arange(max(distances) + 1 / mesh, 40, 1 / mesh)]
                )
                for f in tail:
                    h0 = (b + d - f - 2 * x * y) / (2 * sqrt(s * t))
                    if abs(h0) > 1 + 1.0e-8:
                        continue
                    l = label((a, b, d, c, e, f))
                    if l not in quads:
                        quads[l] = len(quads)
                        v = sqrt(tscale[ti] * tscale[tj])
                        ns = sizes.get(a, 4319 * (a / 4) ** 7) / (2 * mesh if a > max(short) else 1)
                        sc = v * v / ns * 1.5 / sqrt(s * t) * max(0.0, 1 - h0**2) ** 6
                        if f > max(short):
                            sc /= 2 * mesh
                        qscale.append(max(0.01 * v, sc))
                    marks1.append((i * m + j, quads[l], h0, 1 / sqrt(tscale[ti] * tscale[tj])))
        if marks1:
            marks.append((a, types, np.array(sizes0), marks1))
    print("start", main, mesh, k, h, extra, len(triangles), len(quads), len(marks), flush=True)
    if quads:
        Q = cp.Variable(len(quads), nonneg=True)
        U = cp.multiply(np.array(qscale), Q)
        for a, types, sa, marks1 in marks:
            m = len(types)
            ti = [c[4] for c in types]
            ii, jj, f, scale = map(np.array, zip(*marks1))
            Z = gang(f, h, 15)
            nn = sizes.get(a, 4319 * (a / 4) ** 7 / (2 * mesh if a >= 10 else 1))
            d = (nn / sa) ** 0.5
            for j in range(h + 1):
                H = sparse.csr_matrix((Z[:, j] * scale, (ii, jj)), shape=(m * m, len(quads)))
                r = cp.reshape(H @ U, (m, m), order="C") + cp.diag(T[ti])
                if not j:
                    r = cp.multiply(np.outer(d, d), r)
                    if a in short:
                        v = cp.reshape(T[ti], (m, 1), order="C")
                        r = cp.bmat(
                            [[cp.reshape(fx[short.index(a)], (1, 1), order="C"), v.T], [v, r]]
                        )
                C.append(r >> 0)
    if beta == -1:
        obj = fx[0]
    elif beta == -2:
        obj = fx[1]
    else:
        obj = (beta * X[0] + X[1]) / (beta * 4320 + 61440)
    p = cp.Problem(cp.Maximize(obj), C)
    val = p.solve(
        solver="CLARABEL",
        max_threads=1,
        max_iter=150,
        tol_gap_rel=1.0e-6,
        tol_gap_abs=1.0e-6,
        tol_feas=1.0e-6,
    )
    print(
        "result",
        main,
        mesh,
        k,
        h,
        extra,
        beta,
        val,
        p.status,
        np.round(X.value, 1),
        time() - t0,
        flush=True,
    )
    if pr:
        for (a, b, c), i in triangles.items():
            v = Y.value[i]
            if v > 50 and (pr > 1 or a == 4 and b == 4):
                print(a, b, c, round(v / X.value[short.index(a)], 4), flush=True)
    return val


if __name__ == "__main__":
    tetra(*(map(int, sys.argv[1:5])), *map(float, sys.argv[5:]))
