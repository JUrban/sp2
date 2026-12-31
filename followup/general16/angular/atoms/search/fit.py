"""Reconstruct the numerical fits for the five examples."""

import json
import os
import sys
import time
from fractions import Fraction
from itertools import combinations_with_replacement, permutations
from math import comb
from pathlib import Path

import clarabel as cl
import numpy as np
from scipy import sparse


def g(t, d, n=16):
    x, y = np.ones_like(t), t
    p = [y]
    for j in range(1, d):
        x, y = y, ((2 * j + n - 2) * t * y - j * x) / (j + n - 2)
        p.append(y)
    return np.array(p).T


def matrix(v, r, c, sh):
    return sparse.csc_matrix((np.broadcast_to(v, len(r)), (r, c)), shape=sh)


def tri(i, j):
    return j * (j + 1) // 2 + i


class Fit:
    def __init__(self, N, deg=13, d=18, proj=0.945):
        self.N = N
        self.d = d
        self.deg = deg
        self.proj = proj
        self.start = time.time()

    def f(self, t, case):
        """Maximize the margin in the center and projected positivity tests."""
        N = self.N
        m = len(t)
        V = np.array(list(combinations_with_replacement(np.arange(m), 3)))
        U = t[V]
        a = np.roll(U, -1, axis=1)
        b = np.roll(U, 1, axis=1)
        E = (U - a * b) / np.sqrt((1 - a * a) * (1 - b * b))
        V = V[np.max(abs(E), axis=1) < self.proj]
        i, j, k = V.ravel(), np.roll(V, -1, axis=1).ravel(), np.roll(V, 1, axis=1).ravel()
        p = np.arange(len(V)).repeat(3)
        w = len(V)
        q = m + w
        idx = np.arange(m)
        e = idx * 0
        E = sparse.vstack(
            [
                sparse.hstack([sparse.eye(m), -matrix(1 / 3.0, i, p, (m, w))]),
                matrix(1.0, e, idx, (1, q)),
            ]
        ).tocsc()
        U = t[i]
        a = t[j]
        b = t[k]
        r = np.sqrt((1 - a * a) * (1 - b * b))
        x = (U - a * b) / r
        H = g(x, self.deg, 15)
        Y = g(t, self.d, 16)
        G = matrix(1.0, np.arange(m), np.arange(m), (m, q))
        dg = matrix(1.0, tri(idx, idx), idx, (tri(0, m), q))
        ii = np.minimum(j, k)
        jj = np.maximum(j, k)
        F = (N - 2) / 3 * np.where(j == k, 1.0, 1 / np.sqrt(2.0))
        # blocks scaled for direct optimization
        scales = 1.0 / np.maximum(1.0, N / (4 ** (1.0 + np.arange(self.d) * 0.46)))
        A = [sparse.csc_matrix((N - 1) * scales[:, None] * Y.T) @ G]
        B = [scales]
        R = [scales]
        dgs = dg[:, :m] @ self.r
        sc = 1.0 / np.maximum(
            1.0, N / (3 + np.arange(self.deg + 1)) ** (1.0 + np.arange(self.deg + 1) * 0.39)
        )
        for l in range(self.deg + 1):
            W = dg + matrix(F * (1.0 if l == 0 else H[:, l - 1]), tri(ii, jj), p + m, dg.shape)
            A.append(sc[l] * W)
            B.append(np.zeros(W.shape[0]))
            R.append(sc[l] * dgs)
        power = float(os.getenv("POWER", ".1"))

        A = [a * s ** (power - 1) for a, s in zip(A, [scales[0]] + list(sc))]
        A[0] = sparse.csc_matrix((N - 1) * scales[:, None] ** power * Y.T) @ G
        B[0] = scales**power
        R[0] = scales**power
        R[1:] = [dgs * s**power for s in sc]
        scales = scales**power
        sc = sc**power
        D = sparse.vstack([E] + [-u for u in A]).tocsc()
        D.eliminate_zeros()
        rhs = np.concatenate([np.r_[np.zeros(m), 1.0]] + B)
        norm = np.concatenate([np.zeros(m + 1)] + R)
        par = cl.DefaultSettings()
        par.verbose = False
        par.max_threads = 1
        par.tol_gap_abs = par.tol_gap_rel = par.tol_feas = float(os.getenv("TOL", "2.0e-8"))
        par.max_iter = 200
        par.max_step_fraction = 0.99
        par.static_regularization_constant = 1.0e-9
        par.chordal_decomposition_enable = False
        # optimize primal arrays
        Ap = sparse.hstack([D.T.T, norm[:, None]])
        # rows E, -A, columns norm. RHS equality signs
        bt = rhs.copy()
        eye = sparse.hstack([-sparse.eye(q), sparse.csc_matrix((q, 1))])
        if case in ["full", "fail"]:
            extra = rows(t, N, V, Y)
            ne = extra.shape[0]
            if case == "full":
                center, y0 = shape(E, V, N, t, idx)
            else:
                scale = N / 16.0
                vv = np.r_[
                    (3 - 3 * scale) * (N - 1) * t * t,
                    (N - 1) * (N - 2) * np.prod(t[V], axis=1),
                    0.0,
                ]
                center = sparse.csc_matrix(vv[None, :]) / N**2
                y0 = (-1 + 3 * scale - 2 * scale * scale) / N**2
                y0 = np.atleast_1d(y0)
            Ap = sparse.vstack(
                [sparse.hstack([-extra, sparse.csc_matrix((ne, 1))]), eye, center, Ap]
            ).tocsc()
            bt = np.r_[np.zeros(q + ne), y0, bt]
            cones = [
                cl.NonnegativeConeT(q + ne),
                cl.ZeroConeT(m + 1 + len(y0)),
                cl.NonnegativeConeT(self.d),
            ] + [cl.PSDTriangleConeT(m)] * (self.deg + 1)
        else:
            Ap = sparse.vstack([eye, Ap]).tocsc()
            bt = np.r_[np.zeros(q), bt]
            cones = [cl.NonnegativeConeT(q), cl.ZeroConeT(m + 1), cl.NonnegativeConeT(self.d)] + [
                cl.PSDTriangleConeT(m)
            ] * (self.deg + 1)
        par.verbose = bool(os.getenv("VERBOSE"))
        par.static_regularization_constant = float(os.getenv("REG", "1.e-10"))
        solver = cl.DefaultSolver(
            sparse.csc_matrix((q + 1, q + 1)), np.r_[np.zeros(q), -1.0], Ap, bt, cones, par
        )
        res = solver.solve()
        val = -(res.obj_val + res.obj_val_dual) / 2
        if not np.isfinite(val):
            raise ArithmeticError(res.status)
        z = np.array(res.x[:q])
        print(
            case, res.status, "margin", val, "time", round(time.time() - self.start, 2), flush=True
        )
        return V, z[m:]


def cap(s, D=14):
    if s >= 0.5:
        return 10000
    if s < -1.000000001:
        return 1
    if s < -1e-10:
        return min(D + 1, int(1 - 1 / s + 1e-10))
    if s < 1e-9:
        return 2 * D
    if D * s * s < 1:
        # Rounded cubic bound on this grid, used only to guide the search.
        p = (1 + s) / (1 + D * s)
        val = (1 - s) * (1 + p) ** 2 / ((2 * p - s) / D - s * p * p)
        return min(210, int(val + 1.0e-7))
    return 210


def rows(t, N, V, Y):
    m = len(t)
    w = len(V)
    x = t[0]
    sz = m + w
    i, j, k = V.ravel(), np.roll(V, -1, axis=1).ravel(), np.roll(V, 1, axis=1).ravel()
    p = np.arange(w).repeat(3)
    steps = int(os.getenv("ANGLES", "8"))
    theta = np.linspace(0, np.pi, steps + 1)
    co = np.cos(theta)
    si = np.sin(theta)
    rv = []
    rs = []
    cs = []
    rnum = 0

    def add(l, mult, fr, b0, idx):
        nonlocal rnum
        # Irrelevant weights skipped, at each t find all nonzero directions
        q = np.flatnonzero(np.max(fr, axis=0) > 1.0e-12)
        if not len(q):
            return
        pos, rpos = np.nonzero(fr[:, q] > 0)
        id = idx[pos]
        cc = q[rpos]
        c = np.r_[np.full(len(q), l), m + p[id]]
        rc = np.r_[np.arange(len(q)), rpos] + rnum
        val = np.r_[b0[q] * (1 - float(os.getenv("CUT", "0"))), -mult * fr[pos, cc]]
        rv.append(val)
        cs.append(c)
        rs.append(rc)
        rnum += len(q)

    for l, a in enumerate(t):
        idx = np.flatnonzero(i == l)
        if not len(idx):
            continue
        uu = t[j[idx], None]
        vv = t[k[idx], None]
        lo = co / np.sqrt(2 + 2 * a)
        hi = si / np.sqrt(2 - 2 * a)

        ua = lo + hi
        va = lo - hi
        t1 = ua * uu + va * vv
        t2 = va * uu + ua * vv
        phi = lambda z: np.maximum(2 * np.maximum(z, 0) ** 2 - 1, 0.0)
        pa = phi(t1)
        pb = phi(t2)
        fr = (pa + pb) * 0.5
        K = 1 + 15 * (2 * x - 1)
        if os.getenv("ONLY"):
            K = float(os.getenv("ONLY"))
        e1 = co * np.sqrt((1 + a) / 2) + si * np.sqrt((1 - a) / 2)
        e2 = co * np.sqrt((1 + a) / 2) - si * np.sqrt((1 - a) / 2)
        budget = K - phi(e1) - phi(e2)
        val = (N - 2) / 3
        add(l, val, fr, budget, idx)
        if os.getenv("SIMPLE"):
            continue
        # conditional mean degree in exact top angle
        q = (x - 2 * x * x / (1 + a)) / (1 - 2 * x * x / (1 + a)) if 1 + a > 2 * x * x else -10000
        mx = cap(q)
        if os.getenv("WEAK"):
            mx = max(mx, 210) if q >= -1.0e-12 else 15
        if os.getenv("NOINT"):
            continue
        if os.getenv("NOFLOOR") and q < 0:
            mx = min(15, 1 - 1 / q)
        win = ((j[idx] == 0) & (k[idx] == 0))[:, None] * 1.0
        add(l, val, win, np.array([mx]), idx)
        if x > 0.5000001:
            continue
        # stronger positive bisectors
        power = np.arange(3, 18)
        h = 1 + a
        s = np.maximum(uu + vv, 0.0)
        b1 = (power - 2) * (power - 1 - power * h)
        mult = (power - 1) * s * s - power * h
        f = np.maximum(0.0, mult)
        f[:, b1 <= 0] = 0
        if os.getenv("NORANK"):
            continue
        add(l, val, f, np.maximum(0, b1), idx)
    A = matrix(np.concatenate(rv), np.concatenate(rs), np.concatenate(cs), (rnum, sz))
    scaling = 1 / np.maximum(np.asarray(abs(A).max(axis=1).toarray()).ravel(), 1.0) ** float(
        os.getenv("AA", ".7")
    )

    return sparse.diags(scaling) @ A


def shape(E, V, N, t, idx):
    # centered cyclic traces
    limit = int(os.getenv("LC", "6"))
    limmax = int(os.getenv("LCM", "12"))
    L = max(4, limit)
    d = np.array([comb(15 + k, k) - (comb(13 + k, k - 2) if k >= 2 else 0) for k in range(L + 1)])
    P = np.column_stack([np.ones(len(t)), g(t, L)])
    Q = np.array([P[V[:, i]] for i in range(3)])
    parts = []
    rhs = []
    label = []
    for a, b, c in combinations_with_replacement(range(L + 1), 3):
        if b == 0:
            continue
        if a + b + c > limmax or c > limit:
            continue
        if os.getenv("SUB") and (b > int(os.getenv("SUB"))):
            continue
        if os.getenv("REPEAT") and a != b and b != c:
            continue
        if os.getenv("DOUBLE") and not a == b == c:
            continue
        # coefficient sums on pairs and distinct triples
        pairs = [(a, b), (b, c), (c, a)]
        B = np.sum([P[:, i] * P[:, j] for i, j in pairs], axis=0)
        B0 = 1.0
        for i, j, k in [(a, b, c), (b, c, a), (c, a, b)]:
            if i == j:
                B -= N / d[i] * (P[:, i] * P[:, k])
                B0 -= N / d[i]
        if a == b == c:
            B0 += 2 * (N / d[a]) ** 2
        Z = sum(Q[0, :, i] * Q[1, :, j] * Q[2, :, k] for i, j, k in permutations([a, b, c])) / 6
        row = np.r_[(N - 1) * B, (N - 1) * (N - 2) * Z, 0.0]
        scale = max(np.linalg.norm(row, np.inf), 1.0)
        parts.append(row / scale)
        rhs.append(-B0 / scale)
        label.append((a, b, c))
    print("locks", len(rhs), flush=True)
    return sparse.csc_matrix(np.array(parts)), np.array(rhs)


here = Path(__file__).resolve().parent


def run(case, inp):
    t = np.array(inp["t"])
    n = inp["N"]
    L = Fraction(str(inp["L"]))
    proj = 0.998
    k = 11 if case == "short" else 12
    power = {"contact": 1, "short": 0.75, "wide": 0.85}.get(case, 0.94)
    if case in ["full", "fail"]:
        proj = 0.99
    os.environ.update(
        POWER=str(power),
        REG="1e-10",
        TOL="2e-10",
        AA=".65",
        LC="5",
        ANGLES="98" if case == "full" else "144",
        CUT=".0022" if case == "full" else ".002",
    )
    p = Fit(n, k, 16, proj)
    p.r = np.array(inp["r"])
    V, v = p.f(t, case)
    C = 10**10
    if L > 4:
        C *= L.numerator
    vals = np.rint(t * C).astype(np.int64)
    assert int(vals[0]) * L == C * (L - 2)
    q = np.rint(v * 10**17).astype(np.int64)
    data = {
        "radius": [L.numerator, L.denominator],
        "size": n,
        "base": C,
        "cos": vals.tolist(),
        "orbits": [x + [p] for x, p in zip(V.tolist(), q.tolist()) if p > 0],
    }
    ref = here.parent
    if case in ["full", "fail"]:
        ref = ref / "planes"
    orig = json.loads((ref / (case + ".json")).read_text())
    print(case, "matched", orig == data, flush=True)
    if os.getenv("OUT"):
        (Path(os.environ["OUT"]) / (case + ".json")).write_text(
            json.dumps(data, separators=(",", ":")) + "\n"
        )


if __name__ == "__main__":
    d = json.loads((here / "mesh.json").read_text())
    for name in sys.argv[1:] or d:
        run(name, d[name])
