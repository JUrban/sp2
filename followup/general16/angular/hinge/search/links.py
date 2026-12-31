"""Finite tests on contact paths inside a spherical code. Numerical only."""

import importlib.util
import itertools
import math
import os
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import sys
import time

import clarabel as cl
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, vstack, diags, csc_matrix, eye
from scipy.special import eval_gegenbauer

data = Path(__file__).resolve().parents[2] / "atoms" / "planes"
sys.path.insert(0, str(data))
from directional import read


def mesh():
    N, C, T, Z = read(data / "full.json")
    return np.array(T) / C


def basis(x, d=14, deg=24):
    k = np.arange(1, deg + 1)
    return eval_gegenbauer(k, d / 2 - 1, np.asarray(x)[..., None]) / eval_gegenbauer(
        k, d / 2 - 1, 1
    )


def trig(x, n, d=25):
    if n > 2:
        return basis(np.asarray(x), n, d)
    if n == 2:
        return np.cos(np.arccos(np.clip(x, -1, 1))[..., None] * np.arange(1, d + 1))
    assert n == 1
    return np.asarray(x)[..., None]


def umax(T, p, n, d=25):
    if p > 1.0 + 1.0e-9:
        return 0
    if p > 1.0 - 1.0e-9 or n <= 0:
        return 1
    v = (T - p) / (1 - p)
    v = v[v >= -1.0 - 1.0e-9]
    if n == 1:
        return 1 + int(np.any(v < -1 + 1.0e-9))
    if not v.size:
        return 1
    if v.max() < -1.0e-10 and np.max(v) < -1.0 / n + 1.0e-10:
        return math.floor(1.0 - 1.0 / v.max() + 1.0e-7)
    g = trig(v, n, d)
    res = linprog(
        np.full(g.shape[1], 1.0),
        A_ub=g,
        b_ub=-np.ones(g.shape[0]),
        bounds=(0, None),
        method="highs",
        options={"threads": 1},
    )
    return math.floor(1 + res.fun + 1.0e-7) if res.success else 10000


def x(m, i):
    return ("x", m, i)


def b(m):
    if m < 2:
        return ("b", m)
    return x(m - 2, 0)


def y(m, i, j):
    a, c = sorted([i, j])
    if a == 0:
        return x(m + 2, c)
    return ("y", m, a, c)


S = np.cumprod([1.0, 500, 150, 68, 35, 23, 17, 14, 11, 10, 9, 7, 5, 4, 3, 2, 1])
# S_0=1 b1, S_1=b2, S_2=b3 ... x_m / S_m
SX = np.array(
    [
        550,
        20000,
        2.0e6,
        8.0e7,
        2.0e9,
        5.0e10,
        5.0e11,
        7.0e12,
        7.0e13,
        6.0e14,
        4.0e15,
        2.0e16,
        1.0e17,
        3.0e17,
        9.0e17,
        1.0e18,
    ]
)
SZ = np.array(
    [
        230000,
        2.0e6,
        3.0e7,
        7.0e8,
        9.0e9,
        2.0e11,
        1.0e12,
        2.0e13,
        1.0e14,
        9.0e14,
        6.0e15,
        3.0e16,
        2.0e17,
        5.0e17,
        1.0e18,
        2.0e18,
    ]
)


def scale(k):
    if k[0] == "p":
        return 100000.0
    if k[0] == "z":
        return SZ[k[1]]
    if k[0] == "b":
        return 1.0
    if k[0] == "x":
        return SX[k[1]]
    if k[0] == "y":
        return SX[k[1] + 2]
    return 1.0


class LP:
    def __init__(self):
        self.v = {}
        self.rows = []
        self.c = []
        self.r = []
        self.val = []
        self.rhs = []

    def ge(self, ls, rhs, label):
        R = len(self.rows)
        for a, w in ls:
            if w != 0:
                self.r.append(R)
                self.c.append(self.v.setdefault(a, len(self.v)))
                self.val.append(w * scale(a))
        self.rhs.append(-rhs)
        self.rows.append(label)

    def eq(self, ls, rhs, label):
        self.ge(ls, rhs, label)
        self.ge([(a, -w) for a, w in ls], -rhs, label)

    def matrix(self):
        D = coo_matrix(
            (-np.array(self.val), (self.r, self.c)), shape=(len(self.rows), len(self.v))
        ).tocsc()
        s = 1 / np.maximum(np.asarray(abs(D).max(axis=1).toarray()).ravel(), 1.0e-12)
        return D, s


def tang(kmax):
    return sorted(set(range(1, min(55, kmax) + 1)) | set(range(58, kmax, 3)) | {kmax})


def add(lp, T, M=6, deg=24):
    L = len(T)
    for m in range(M + 2):
        p = m / (2 * m + 2)
        n = 16 - m
        u = umax(T, p, n, deg)
        ok = np.where(T > 2 * p - 1 - 1.0e-9)[0]
        K = trig((T[ok] - p) / (1 - p), n, deg)
        if m > 0:
            for j, w in enumerate(K.T):
                lp.ge([(b(m + 1), 1)] + [(x(m, i), a) for i, a in zip(ok, w)], 0, (m, "H", j + 1))
            for k in tang(u):
                lp.ge(
                    [(b(m + 1), -2 * k), (b(m), k * (k + 1))] + [(x(m, i), 1) for i in ok],
                    0,
                    (m, "N", k),
                )
            lp.ge([(b(m + 1), u - 1)] + [(x(m, i), -1) for i in ok], 0, (m, "U", u))
        for i, t in enumerate(T):
            if i not in ok:
                lp.ge([(x(m, i), -1)], 0, (m, "out", i))
                continue
            if m > 0:
                upper = umax(T, p + (t - p) ** 2 / (1 - p), n - 1, deg)
                lp.ge([(b(m + 1), upper), (x(m, i), -1)], 0, (m, "max", i, upper))
            if m > M:
                continue
            z = p + 2 * (0.5 - p) ** 2 / max(1 + t - 2 * p, 1.0e-14)
            upper = umax(T, z, n - 2, deg)
            lp.ge([(x(m, i), upper), (x(m + 1, i), -1)], 0, (m, "cap", i, upper))
            ids = np.flatnonzero(T >= 2 * z - 1 - 1.0e-9)
            if not len(ids):
                continue
            h = trig((T[ids] - z) / (1 - z), n - 2, deg)
            for j, w in enumerate(h.T):
                lp.ge(
                    [(x(m + 1, i), 1)] + [(y(m, i, r), a) for r, a in zip(ids, w)],
                    0,
                    (m, "W", i, j + 1),
                )
            for k in tang(upper):
                lp.ge(
                    [(x(m + 1, i), -2 * k), (x(m, i), k * (k + 1))]
                    + [(y(m, i, r), 1) for r in ids],
                    0,
                    (m, "J", i, k),
                )
            lp.ge(
                [(x(m + 1, i), upper - 1)] + [(y(m, i, r), -1) for r in ids], 0, (m, "V", i, upper)
            )


def z(m, i, j, k):
    a, c, r = sorted([i, j, k])
    if c == 0:
        return x(m + 1, r)
    return ("z", m, a, c, r)


class SO(LP):
    def __init__(self):
        super().__init__()
        self.blocks = []
        self.sides = []

    def block(self, A, label):
        m, _, l = label
        normalizer = (SZ if l == 0 else SX)[m] / S[m]
        for i in range(len(A)):
            for j in range(len(A)):
                A[i][j] = [(v, w / normalizer) for v, w in A[i][j]]
        self.blocks.append(A)
        self.sides.append(label)

    def solve(self, obj):
        D0, w = self.matrix()
        R = []
        C = []
        W = []
        dims = []
        idx = 0
        for mat in self.blocks:
            n = len(mat)
            dims.append(n)
            for j in range(n):
                for i in range(j + 1):
                    fac = 1.0 if i == j else math.sqrt(2.0)
                    for a, w0 in mat[i][j]:
                        R.append(idx)
                        C.append(self.v.setdefault(a, len(self.v)))
                        W.append(-fac * w0 * scale(a))
                    idx += 1
        cost = np.zeros(len(self.v))
        for k, w0 in obj:
            cost[self.v[k]] = w0
        A = coo_matrix((W, (R, C)), shape=(idx, len(self.v))).tocsc()
        if len(self.v) > D0.shape[1]:
            from scipy.sparse import hstack

            D0 = hstack([D0, csc_matrix((D0.shape[0], len(self.v) - D0.shape[1]))])
        N = len(self.v)
        AA = vstack([diags(w) @ D0, -eye(N), A]).tocsc()
        AA.eliminate_zeros()
        rhs = np.r_[w * self.rhs, np.zeros(N + idx)]
        cones = [cl.NonnegativeConeT(N + len(w))] + [cl.PSDTriangleConeT(d) for d in dims]
        par = cl.DefaultSettings()
        par.max_threads = 1
        par.max_iter = 200
        par.verbose = bool(os.getenv("VERBOSE"))
        par.chordal_decomposition_enable = False
        par.tol_gap_abs = par.tol_gap_rel = par.tol_feas = float(os.getenv("TOL", "1.e-8"))
        par.static_regularization_constant = 1.0e-10
        solver = cl.DefaultSolver(csc_matrix((N, N)), cost, AA, rhs, cones, par)
        r = solver.solve()
        self.result = {k: r.x[v] * scale(k) for k, v in self.v.items()}
        self.res = r
        self.dual = w * np.array(r.z[: len(self.rows)])
        self.ps = []
        st = N + len(w)
        for d, l in zip(dims, self.sides):
            self.ps.append((l, np.linalg.norm(r.z[st : st + d * (d + 1) // 2])))
            st += d * (d + 1) // 2
        return r


@lru_cache(maxsize=None)
def exactu(T, q, n):
    return umax(np.array(T), q, n, 18)


def triangles(A, T, m, deg=11, caps=1):
    p = m / (2 * m + 2)
    n = 16 - m
    t = (T - p) / (1 - p)
    I = np.flatnonzero(t >= -1.0 - 1.0e-9)
    im = np.flatnonzero(t > -1.0 + 1.0e-9)
    D = len(I)
    triples = defaultdict(list)
    maxn = umax(T, p, n, 24)
    for i, j, k in itertools.product(I, I, I):
        u, v, w = t[i], t[j], t[k]
        # i fixed pair, j,k others
        if 1 + 2 * u * v * w - u * u - v * v - w * w < -1.0e-10:
            continue
        if j > k:
            continue
        if j in im and k in im:
            val = (u - v * w) / math.sqrt((1 - v * v) * (1 - w * w))
            if n - 1 > 1:
                co = trig(np.array([val]), n - 1, deg).ravel()
            else:
                if abs(val) < 0.999999:
                    continue
                co = np.array([val])
        else:
            co = None
        triples[j, k].append((i, z(m, i, j, k), co))
        if not caps or u < -1.0 + 1.0e-9:
            continue
        q = p + (1 - p) * (v * v + w * w - 2 * u * v * w) / (1 - u * u)
        if caps > 1 or q > 0.49:
            bound = exactu(tuple(T), round(q, 12), n - 2)
            A.ge([(x(m, i), bound), (z(m, i, j, k), -1)], 0, (m, "cube", i, j, k, bound))
    for i in I:
        total = [
            (z(m, i, j, k), -1.0)
            for j, k in itertools.product(I, I)
            if 1 + 2 * t[i] * t[j] * t[k] - t[i] ** 2 - t[j] ** 2 - t[k] ** 2 >= -1.0e-10
        ]
        A.ge([(x(m, i), maxn - 2)] + total, 0, (m, "sum", i))

    def mat(n):
        return [[[] for j in range(n)] for i in range(n)]

    def base(i, j):
        return [(x(m, i), 1.0 / S[m])] if i == j else []

    root = max(5, maxn / 2)
    W = mat(D + 1)
    W[0][0] = [(b(m + 1), root**2 / S[m])]
    for j in I:
        W[0][j + 1] = [(x(m, j), root / S[m])]
        for k in range(j, D):
            W[j + 1][k + 1] = base(j, k) + [(v, 1.0 / S[m]) for _, v, l in triples[j, k]]
    A.block(W, (m, "T", 0))
    for l in range(1, deg + 1):
        if n == 2 and l >= 2:
            break
        W = mat(len(im))
        for j in im:
            for k in im[j:]:
                W[j][k] = base(j, k) + [(r, co[l - 1] / S[m]) for _, r, co in triples[j, k]]
        A.block(W, (m, "T", l))
    return triples


def upward(A, T, m, triples):
    p = m / (2 * m + 2)
    t = (T - p) / (1 - p)
    for i, j, k in itertools.combinations_with_replacement(range(len(T)), 3):
        target = z(m + 1, i, j, k)
        if i == j == 0:
            continue
        if not any(r == target for I in triples.values() for _, r, _ in I):
            continue
        R = np.array([[1.0, t[i], t[j]], [t[i], 1, t[k]], [t[j], t[k], 1.0]])
        ev = np.linalg.eigvalsh(R)
        if ev[0] < -1.0e-10:
            A.ge([(target, -1.0)], 0, (m, "lo", i, j, k))
            continue
        if ev[0] < 1.0e-10:
            continue
        proj = p + (0.5 - p) ** 2 / (1 - p) * np.linalg.inv(R).sum()
        cap = exactu(tuple(T), round(proj, 12), 13 - m)
        A.ge([(target, -1), (z(m, i, j, k), cap)], 0, (m, "tr", i, j, k, cap))


def path(i, j, k):
    if i > k:
        i, k = k, i
    if i == 0:
        return z(1, 0, j, k)
    if j == 0:
        return y(0, i, k)
    return ("p", i, j, k)


def products(T, i, j, k):
    # fixed x,y at contact; w at .5 to x and T[i] to y, q at .5 to y and T[k] to x. wq=T[j].
    p = (0.25 + T[i] ** 2 - 0.5 * T[i]) / 0.75
    q = (0.25 + T[k] ** 2 - 0.5 * T[k]) / 0.75
    c = (0.5 * (T[i] + T[k]) - 0.5 * (0.25 + T[i] * T[k])) / 0.75
    return (T[j] - c) / math.sqrt((1 - p) * (1 - q))


def side(T, i, j, k):
    p = (0.25 + T[i] ** 2 - 0.5 * T[i]) / 0.75
    q = (0.25 + T[k] ** 2 - 0.5 * T[k]) / 0.75
    c = (0.25 + T[i] * T[k] - 0.25 * (T[i] + T[k])) / 0.75
    return (T[j] - c) / math.sqrt((1 - p) * (1 - q))


def solvepaths(A, T, lmax=4, ps=2, aggr=1):
    I = np.flatnonzero(T > -0.5 + 1.0e-9)
    n = len(I)
    K = np.arange(len(T))

    def mat(n):
        return [[[] for j in range(n)] for i in range(n)]

    def cols(q):
        out = []
        for j, u in enumerate(q):
            if abs(u) > 1 + 1.0e-8:
                continue
            co = np.r_[1.0, trig(np.array([u]), 14, lmax).ravel()]
            out.append((j, co))
        return out

    S = 1.0e6
    SAME = {}
    CROSS = {}
    for i, k in itertools.product(I, I):
        SAME[i, k] = cols(side(T, i, K, k))
        CROSS[i, k] = cols(products(T, i, K, k))
    if aggr:
        for l in range(0, lmax + 1):
            for s in (-1, 1):
                aug = s == 1 and l == 0
                d = len(I) - (s == -1) + int(aug)
                W = mat(d)
                if aug:
                    W[-1][-1] = [(x(0, 0), 500**2 / S)]
                    for i in I:
                        W[i][-1] = [(z(0, 0, 0, i), 500.0 / S)]
                for i in I:
                    if i == 0 and s == -1:
                        continue
                    for k in I[i:]:
                        same = [(z(1, i, j, k), co[l]) for j, co in SAME[i, k]]
                        if i == k:
                            same.append((z(0, 0, 0, i), 1.0))
                        if i == 0:
                            v = same
                        else:
                            opp = [(path(i, j, k), co[l]) for j, co in CROSS[i, k]]
                            v = [(a, b / 2) for a, b in same] + [(a, s * b / 2) for a, b in opp]
                        W[i - (s == -1)][k - (s == -1)] = [(a, f / S) for a, f in v]
                A.block(W, (1, "+" if s == 1 else "-", l))
    for i in I[1:]:
        t = T[i]
        w = 0.5 / (1.0 + t)
        wm = exactu(tuple(T), round(w, 12), 14)
        wco = cols((T - w) / (1 - w))
        for j in K[1:]:
            s = T[j]
            r = (0.25 + s * s - s * t) / (1 - t * t)
            if r > 1 - 1.0e-9:
                continue
            rm = exactu(tuple(T), round(r, 12), 14)
            h = (0.5 + s) / (2 * (1 + t))
            cc = cols((T - h) / math.sqrt((1 - r) * (1 - w)))
            if not cc:
                continue
            C = z(0, i, 0, j)
            for k, co in cc:
                if k not in I:
                    raise ValueError((i, j, k))
            row = [(path(i, j, k), 1.0) for k, _ in cc]
            A.ge([(C, wm)] + [(r0, -1) for r0, _ in row], 0, ("Wmax", i, j))
            A.ge([(x(1, i), rm)] + [(r0, -1) for r0, _ in row], 0, ("Rmax", i, j))
            A.ge([(C, -wm), (x(1, i), -rm), (x(0, i), wm * rm)] + row, 0, ("wmin", i, j))
            # orthogonal moment in W and R. The squared norm of sum from R is at most rm|R|.
            for l in range(1, ps + 1):
                WW = [(x(1, i), 1.0)] + [(y(0, i, k), co[l]) for k, co in wco]
                cros = [(path(i, j, k), co[l]) for k, co in cc]
                RR = [(C, rm)]
                D1 = 1.0 / max(100, 400 * wm)
                D2 = 1.0 / max(1000, rm * 10000)
                W = mat(2)
                W[0][0] = [(a, b * D1) for a, b in WW]
                W[1][1] = [(a, b * D2) for a, b in RR]
                W[0][1] = [(a, b * math.sqrt(D1 * D2)) for a, b in cros]
                A.block(W, (1, "p", l))
    return


def import_file(name, f):
    spec = importlib.util.spec_from_file_location(name, str(f))
    a = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(a)
    return a


ft = import_file("other", data.parent / "search" / "fit.py")


def planar(A, T, I):
    V = []
    for j, k in itertools.product(I, I):
        for i in I:
            if not i <= j <= k:
                continue
            u, v, w = T[i], T[j], T[k]
            if 1 + 2 * u * v * w - u * u - v * v - w * w < -1.0e-10:
                continue
            V.append([i, j, k])
    V = np.array(V)
    m = len(I)
    N = 6940
    H = ft.rows(T, N, V, None).tocsr()
    weights = np.where(
        V[:, 0] == V[:, 2], 1, np.where((V[:, 0] == V[:, 1]) | (V[:, 1] == V[:, 2]), 3, 6)
    )
    y = [(x(0, i), 1.0) for i in I] + [(z(0, *v), w / (N - 2)) for v, w in zip(V, weights)]
    for i in range(H.shape[0]):
        r = H.indptr[i]
        s = H.indptr[i + 1]
        A.ge([(y[j][0], y[j][1] * q) for j, q in zip(H.indices[r:s], H.data[r:s])], 0, ("plane", i))


def run(T, level=1, ncenter=0, mode=1, deg=11, caps=0, ee=0, diag=0):
    tic = time.time()
    I = np.arange(len(T))
    A = SO()
    A.eq([(b(1), 1.0)], 1, ("normal",))
    if level >= 0:
        add(A, T, max(0, level - 1), 17)
    # pairs
    for l, v in enumerate(trig(T, 16, 19).T):
        A.ge([(b(1), 1)] + [(x(0, i), w) for i, w in enumerate(v)], 0, ("H", l + 1))
    if int(os.getenv("MASK", "1")):
        planar(A, T, I)
    # triples
    for m in range(0, max(level, 0) + 1):
        tr = triangles(
            A,
            T,
            m,
            deg if m == 0 else int(os.getenv("HS", "6")),
            caps if m else int(os.getenv("BC", "0")),
        )
        if m > 0 and mode:
            upward(A, T, m - 1, tr)
    for i in I:
        t = T[i]
        pairs = []
        for j, k in itertools.product(I, I):
            u, v = T[j], T[k]
            if 1 + 2 * u * v * t - t * t - u * u - v * v < -1.0e-10:
                continue
            pairs.append((z(0, i, j, k), -1))
        if ncenter > 0:
            A.eq(pairs + [(x(0, i), ncenter - 2)], 0, ("cons", i))
        elif ncenter < 0:
            A.ge(pairs + [(x(0, i), -ncenter - 2)], 0, ("cons", i))
    if int(os.getenv("PATHS", "0")):
        solvepaths(
            A, T, int(os.getenv("HD", "4")), int(os.getenv("PD", "2")), int(os.getenv("AGGR", "1"))
        )
    if ee:
        for i, t in enumerate(T):
            if t <= -0.2497:
                for j, u in enumerate(T):
                    if u >= 0.29 and u < 0.4997:
                        A.ge(
                            [(x(0, i), 198), (x(1, i), -66), (z(0, i, 0, j), -1)],
                            0,
                            ("escape", i, j),
                        )
    t1 = time.time()
    res = A.solve([(x(0, i), -1) for i in I])
    V = A.result
    print(
        "estimate",
        level,
        ncenter,
        mode,
        ee,
        len(A.v),
        len(A.rows),
        res.status,
        1 - 550 * res.obj_val,
        1 - 550 * res.obj_val_dual,
        "in",
        round(t1 - tic, 2),
        round(time.time() - t1, 2),
        flush=True,
    )
    g = np.array([V[x(0, i)] for i in I])
    if diag and np.isfinite(res.obj_val):
        print("T", T)
        print("g", np.round(g, 4))
        print("m", np.round([V.get(x(1, i), 0) / max(g[i], 1.0e-6) for i in I], 4))
        print(
            "n",
            np.round(
                [
                    2
                    + sum(V.get(z(0, i, j, k), 0) for j, k in itertools.product(I, I))
                    / max(g[i], 1.0e-6)
                    for i in I
                ],
                4,
            ),
        )
        print("blocks", [(l[0], l[-1], float("%.5g" % w)) for l, w in A.ps if w > 1.0e-5])
        for i, w in enumerate(A.dual):
            k = A.rows[i]
            if k[0] != 0 or k[1] != "tr" or w * np.abs(V[z(1, *k[2:5])]) < 1.0e-6:
                continue
            print(k, round(550 * w * V[z(1, *k[2:5])], 8))
    return A
