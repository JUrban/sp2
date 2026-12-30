"""Sampled two- and four-center moment relaxation for the complementary bands. No proof."""

import numpy as np
from itertools import permutations, product, combinations, combinations_with_replacement
from math import sqrt, pi
from functools import lru_cache
import sys
import cvxpy as cp
from scipy import sparse
from time import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[6]))
sys.path.insert(0, str(Path(__file__).resolve().parents[9] / "solo16/four"))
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


def bound(t):
    alpha = t / (4 + t)
    # degree2 and degree3 (y-g)(y+a)^2
    a = (1 - alpha) / (1 - 15 * alpha)
    y = np.linspace(0.09, 3, 200)
    c = (2 * y[None, :] - alpha[:, None]) / 15 - alpha[:, None] * y**2
    b = ((1 + y[None, :]) ** 2 * (1 - alpha[:, None]) / np.where(c > 1e-8, c, 1e-9)).min(axis=1)
    return np.minimum.reduce(
        [
            b,
            np.where(a > 0, 30 * a, 1e8),
            np.where(alpha < 0, 1 - 1 / np.minimum(alpha, -1e-6), 1e8),
        ]
    )


def tetra(main=8, mesh=1, k=17, h=7, beta=1, extra=1, pr=0):
    t0 = time()
    from prices import allp
    import os

    distances = [4.0] + [
        a / mesh
        for a in range(6 * mesh, 32 * mesh + 1)
        if a % (4 * mesh) >= 2 * mesh or a % (4 * mesh) == 0
    ]
    short = [a for a in distances if a <= main]
    if os.getenv("ONLY"):
        short = [float(j) for j in os.getenv("ONLY").split(",")]
    sizes = {
        a: {4: 4320, 6: 61440, 8: 522720, 10: 2211840}.get(a, 90000 / mesh * (a / 7) ** 7)
        for a in distances
    }
    main = len(short)
    W = np.array([sizes[x] for x in short], float)
    fx = cp.Variable(main, nonneg=True)
    X = cp.multiply(W, fx)
    prices = allp(np.array(short[1:]))[3]
    prices[np.array(short[1:]) % 2 == 0] = 0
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

    weights = np.zeros(len(triangles))
    for (a, b, c), i in triangles.items():
        if a == 4 and b == 4:
            if c >= 14:
                t = (c - 8) / 2
                weights[i] = 2 * t * t * (t * t - 1) * (t * t - 4) / 5760
            elif 6 < c < 8 and c in short:
                C.append(
                    Y[i] / sizes[4]
                    <= fx[short.index(c)]
                    * sizes[c]
                    / sizes[4]
                    * float(bound(np.array([4 - c / 2]))[0])
                )
    C.append((weights / sizes[4]) @ Y <= fx[0])
    quads = {}
    qscale = []
    marks = []
    for a in [4] if extra == 0 else distances:
        if h < 0:
            break
        types = []
        sizes0 = []
        out = [(b, c) for b, c in product(short, repeat=2) if extra > 0 or min(b, c) == 4]
        if a == 4 and (extra >= 2 or extra <= 0):
            out += [(4, f) for f in distances if f > max(short) and f < 16]
            if extra >= 3 or extra <= -1:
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
                    else distances
                    + [
                        v
                        for v in np.arange(max(distances) + 1 / mesh, 64.01, 1 / mesh)
                        if v % 4 >= 2 - 1e-8 or abs(v % 4) < 1e-8
                    ]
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
    obj = fx[0] + beta * (prices @ X[1:]) / 4320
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
                print(
                    a,
                    b,
                    c,
                    round(v / X.value[short.index(a)], 4),
                    round(v / X.value[short.index(c)], 4)
                    if c in short and X.value[short.index(c)] > 0
                    else None,
                    flush=True,
                )
    return val


if __name__ == "__main__":
    tetra(*(map(int, sys.argv[1:5])), *map(float, sys.argv[5:]))
