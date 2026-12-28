"""Sampled two- and four-center moment relaxation for two short shells. No proof."""

import numpy as np
from itertools import permutations, product, combinations, combinations_with_replacement
from math import sqrt
from functools import lru_cache
import sys
import cvxpy as cp
from scipy import sparse
from time import time
from pathlib import Path
import os

sys.path.append(str(Path(__file__).resolve().parents[2] / "solo16" / "four"))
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
    cut = int(os.environ.get("CUT", "4"))
    assert cut in (4, 10)
    diff = [u / mesh for u in range(cut * mesh, 4 * max(short) * mesh + 1)]
    distances = sorted(set([4, 6, 8] + diff))
    if os.getenv("SUB"):
        distances = [float(j) for j in os.environ["SUB"].split(",")]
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
    save = os.environ.get("SAVE")
    if save:
        assert mesh == 1 and main == 2 and h >= 0 and extra >= 3 and cut == 4
    eps = float(os.getenv("GAP", "2e-5")) if save else 0
    cutoff = float(os.getenv("ANGLE", ".95")) if save else 2
    bad = set()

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
                    C.append(T[idx] == 0 if save else Y[idx] / sizes[a] <= fx[i])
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
        C.append(R >> (eps * np.eye(R.shape[0]) if save else 0))
    quads = {}
    qscale = []
    marks = []
    for a in ([4] if extra == 0 else distances) if h >= 0 else []:
        if h < 0:
            break
        types = []
        sizes0 = []
        out = list(product(short, repeat=2))
        if a == 4 and extra >= 2:
            out += [(4, f) for f in distances if f not in short and f < 16]
            if extra >= 3:
                out += [(f, 4) for f in distances if f not in short and f < 16]
        if extra >= 4 and a in short:
            out = [(b, c) for b in distances for c in distances if b in short or c in short]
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
                        for v in (
                            i / mesh
                            for i in range(
                                4 * max(short) * mesh + 1, int(os.getenv("TS", "40")) * mesh
                            )
                        )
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
                    if abs(h0) > cutoff:
                        bad.add(quads[l])
                    marks1.append((i * m + j, quads[l], h0, 1 / sqrt(tscale[ti] * tscale[tj])))
        if marks1:
            marks.append((a, types, np.array(sizes0), marks1))
    print("start", main, mesh, k, h, extra, len(triangles), len(quads), len(marks), flush=True)
    if quads:
        Q = cp.Variable(len(quads), nonneg=True)
        U = cp.multiply(np.array(qscale), Q)
        print("Forbidden quads", len(bad))
        for u, l in quads.items():
            if not save:
                break
            for i, j, r in ((0, 1, 3), (0, 2, 4), (1, 2, 5), (3, 4, 5)):
                if tuple(sorted((u[i], u[j], u[r]))) in [(4, 4, 16), (6, 6, 24)]:
                    bad.add(l)
        if os.getenv("SUB"):
            for u, qi in quads.items():
                for i, j, r in ((0, 1, 3), (0, 2, 4), (1, 2, 5), (3, 4, 5)):
                    if (
                        sum(u[z] in short for z in (i, j, r)) >= 2
                        and tuple(sorted((u[i], u[j], u[r]))) not in triangles
                    ):
                        bad.add(qi)
        if bad:
            C.append(Q[list(bad)] == 0)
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
                if extra >= 3 and os.environ.get("SPLIT"):
                    vecs = [(u[0], u[1]) for u in types]
                    if not j and a in short:
                        vecs = [(-1, -1)] + vecs
                    for sign in [1, -1]:
                        left, right, coeff = [], [], []
                        for l, (v, w) in enumerate(vecs):
                            if v > w or (v == w and sign < 0):
                                continue
                            k1 = vecs.index((w, v))
                            if l != k1:
                                left.append(l)
                                right.append(k1)
                                coeff.append(1 / sqrt(2))
                            else:
                                left.append(l)
                                right.append(k1)
                                coeff.append(0.5)
                        if left:
                            M = len(left)
                            Uproj = sparse.csr_matrix(
                                (
                                    np.r_[coeff, sign * np.array(coeff)],
                                    (np.tile(range(M), 2), left + right),
                                ),
                                shape=(M, len(vecs)),
                            )
                            C.append(Uproj @ r @ Uproj.T >> (eps * np.eye(M)))
                else:
                    C.append(r >> (eps * np.eye(r.shape[0]) if save else 0))
    if beta == -1:
        obj = fx[0]
    elif beta == -2:
        obj = fx[1]
    else:
        obj = (beta * X[0] + X[1]) / (beta * 4320 + 61440)
    if beta == -3:
        obj = cp.minimum(fx[0], fx[1])
    if beta == -4:
        C.append(fx[1] >= 1)
        obj = fx[0]
    p = cp.Problem(cp.Maximize(obj), C)
    val = p.solve(
        solver="CLARABEL",
        max_threads=1,
        max_iter=220,
        tol_gap_rel=1.0e-7,
        tol_gap_abs=1.0e-7,
        tol_feas=1.0e-8,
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
    print(
        "cut",
        cut,
        "worst negative eigenvalue",
        min(np.linalg.eigvalsh(t.args[0].value)[0] for t in C if type(t).__name__ == "PSD"),
        "min entry",
        min(v.value.min() for v in p.variables()),
    )
    # Examine only non-vanishing mass in the objective shells.
    if save and val and val > 0:
        import json

        base = 10**7

        def encode(weights, variables, exclude):
            result = []
            for u, i in variables.items():
                if i in exclude:
                    continue
                assert all(int(x) == x for x in u)
                w = round(float(weights[i]) * base)
                if w > 0:
                    result.append(list(map(int, u)) + [w])
            return result

        zeros = {j for u, j in triangles.items() if u in [(4, 4, 16), (6, 6, 24)]}
        d = dict(
            base=base,
            X=[int(round(x * base)) for x in X.value],
            T=encode(Y.value, triangles, zeros),
            Q=encode(U.value, quads, bad),
        )
        Path(save).write_text(json.dumps(d, separators=(",", ":")) + "\n")
    if pr:
        for (a, b, c), i in triangles.items():
            v = Y.value[i]
            if a not in short:
                continue
            if v > 50 and (pr > 1 or a == 4 and b == 4):
                print(a, b, c, round(v / X.value[short.index(a)], 4), flush=True)
    return val


if __name__ == "__main__":
    tetra(*(map(int, sys.argv[1:5])), *map(float, sys.argv[5:]))
