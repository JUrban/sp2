"""Optimize shifted spherical means and auxiliary zonal coefficients at fixed spline."""

from pathlib import Path
import numpy as np
from scipy import sparse
import cvxpy as cp
import json, sys, os
from find_caps import zonal, caps
from math import sqrt


def bl(q, r):
    x = np.sqrt(np.clip(q, 1e-5, None))
    a = (2 - (r - x) ** 2) / (2 * r * x)
    a = np.clip(a, 0.0, 0.999)
    m = 6.5
    u = 1
    j = 0
    for k in range(4):
        j += u * a**k / ((m + 1 + k) * (m + 2 + k))
        u *= -(m - k) / (2 * (1 + k))
    return 2 ** (14 + m) / (np.pi * 3432) * x * r * a ** (m + 2) * j


def proj(s, u, p):
    z = np.clip((s - 10) * p["n"], 0, len(p["rows"]) - 1)
    i = np.minimum(z.astype(int), len(p["rows"]) - 2)
    d = z - i
    t = u / 8
    even = odd = 0
    for k in [3, 2, 1, 0]:
        even = even * t * t + p["rows"][i, k] + d * (p["rows"][i + 1, k] - p["rows"][i, k])
        odd = odd * t * t + p["odd"][i, k] + d * (p["odd"][i + 1, k] - p["odd"][i, k])
    mask = ((s >= 11.75) & (s <= 22)) / p["denom"]
    return even * mask, odd * t * mask


def charge(p, a, b, u, m):
    def val(s, h):
        return np.where((s % 2 == 0) | (s >= 22), np.maximum(0, h), h)

    c = a + 4 + u
    qa, aa = proj(a, u, p)
    qb, ab = proj(b, 8 - u, p)
    if m:
        qc, ac = proj(c, u + 8, p)
        return val(a, qa) + val(b, qb) + val(c, ac)
    return val(a, qa + aa) + val(b, np.maximum(qb * 2, qb + ab))


def sites(n, p):
    v = np.arange(11.75 * n, 22 * n + 1) / n
    out = []
    for m in (0, 1):
        a, b = np.meshgrid(
            np.r_[np.arange(4 + 4 * m, 11, 2), v], np.arange(11.75 * n, (45 - 15 * m) * n + 1) / n
        )
        a, b = a.ravel(), b.ravel()
        u = a + 4 - b
        keep = (a <= b) & (u * u <= 16 * a)
        if m:
            keep &= (u >= -4) & (a + 4 + u >= 11.75)
        a, b, u = a[keep], b[keep], u[keep]
        if not m:
            w = np.r_[4.0, 6.0, 8.0, 10.0, np.linspace(11.75, 22, 32 * n + 1)]
            a, b, u = np.r_[a, w], np.r_[b, w + 4 + 4 * np.sqrt(w)], np.r_[u, -4 * np.sqrt(w)]
        c = charge(p, a, b, u, m)
        ids = c > 1.0e-16
        out.append(np.array([a[ids] + m * (4 + u[ids]), u[ids] + 8 * m, c[ids]]).T)
    return np.vstack(out).T


def factors(x, t, ls):
    return np.array([bl(x - i * t + 4 * i * i, r) * 4320 for i, r in ls]).T


def solve(p, n, coefs, extra=0):
    for k in ["rows", "odd"]:
        p[k] = np.asarray(p[k], float)
    ls = [
        (-1.5, 1.5),
        (-1.25, 2.5),
        (-1.25, 3.5),
        (-1.0, 2.75),
        (0.0, 3.5),
        (1.0, 2.5),
        (0.0, 4.25),
        (1.0, 4.25),
        (1.0, 3.5),
        (-1.25, 4.0),
        (-1.0, 2.25),
        (-1.0, 3.5),
        (0.5, 3.0),
        (-1.25, 3.0),
        (-0.5, 3.25),
    ]
    if extra:
        ls += [
            (l, r)
            for l in np.arange(-1.75, 2, 0.25)
            for r in np.arange(1.75, 4.4, 0.5)
            if (l, r) not in ls
        ]
    x, t, v = sites(n, p)
    print("sites", n, len(x), flush=True)
    m = cp.Variable(len(ls), nonneg=True)
    cost = cp.sum(m)
    choice = [m]
    C = []
    L = factors(x, t, ls)
    mat = [sparse.csr_matrix(L)]
    for shell, y in coefs.items():
        s = int(shell)
        c = np.array(y) / 1e4
        glob = 4 * np.sqrt(s)
        z = cp.Variable(len(c))
        fac = 4320 / sum(c)
        choice.append(z)
        cost += 0.5 * (z[0] + cp.norm(z))

        def val(v):
            return zonal(v / glob, len(c) - 1) * np.sqrt(c)

        u = np.r_[np.linspace(-glob, s + 4 - 11.75, 4001), s + 4 - np.arange(4, 11, 2)]
        if s == 4:
            u = np.r_[u, 8.0]
        C.append(val(u) @ z >= float(os.getenv("MINP", "1e-6")))
        ids = np.where(x == s)[0]
        M = val(t[ids]) * fac
        mat.append(
            sparse.csr_matrix(
                (M.ravel(), (np.repeat(ids, len(c)), np.tile(np.arange(len(c)), len(ids)))),
                shape=(len(v), len(c)),
            )
        )
    X = sparse.hstack(mat, format="csr")
    V = cp.hstack(choice)
    scale = np.maximum(v, 1.0e-11)
    G = sparse.diags(1.0 / scale) @ X
    rhs = v / scale
    idx = np.unique(np.r_[np.arange(0, len(v), len(v) // 250), np.argsort(v)[-150:]])
    for it in range(42):
        C.append(G[idx] @ V >= rhs[idx])
        p = cp.Problem(cp.Minimize(cost), C)
        try:
            p.solve(
                solver="CLARABEL",
                max_threads=1,
                tol_gap_abs=1e-9,
                tol_gap_rel=1e-9,
                tol_feas=1e-9,
                max_iter=100,
            )
        except Exception as e:
            print(e)
            break
        if p.value == np.inf:
            print("failed")
            return None
        R = rhs - G @ V.value
        j = np.argmax(R)
        print(it, p.status, p.value, R[j], x[j], t[j], v[j], flush=True)
        if R[j] < 0.0001:
            break
        idx = np.argsort(R)[-80:]
        idx = idx[R[idx] > 0.00005]
    print("prices", [(ls[i], round(y, 7)) for i, y in enumerate(m.value) if y > 1.0e-7])
    print(
        "shells",
        [(s, 0.5 * (y.value[0] + np.linalg.norm(y.value))) for s, y in zip(coefs, choice[1:])],
    )
    return dict(
        lp=[(*ls[i], y) for i, y in enumerate(m.value) if y > 1.0e-9],
        shells={s: q.value.tolist() for s, q in zip(coefs, choice[1:])},
    )


def prepare(z, choice):
    stored = {}
    for s, cap in z.items():
        while cap[-1] == 0:
            cap.pop()
        r = 4 * sqrt(int(s))
        t = choice["shells"][s]
        fac = 4320 * 1e4 / sum(cap)
        d = [
            round(1e17 * fac * 1.35 * v * sqrt(c / 1e4) / (r if i % 2 else 1))
            for i, (v, c) in enumerate(zip(t, cap))
        ]
        d[0] += round(1e17 * fac * 0.0003)
        stored[s] = [cap, d]
    prices = [
        [-7, 0, 3],
        [-6, 6, 65],
        [-5, 10, 5200],
        [-5, 14, 5],
        [-4, 11, 120],
        [0, 14, 1800],
        [4, 10, 230],
        [4, 17, 100],
        [-5, 16, 2],
        [2, 12, 40],
        [0, 17, 100],
        [4, 14, 300],
    ]
    return dict(prices=prices, aux=stored)


if __name__ == "__main__":
    tab = json.loads(Path(sys.argv[1]).read_text())
    z = caps()
    out = solve(tab, 96, z)
    if out:
        Path(sys.argv[2]).write_text(json.dumps(prepare(z, out)) + "\n")
