"""Optimize the endpoint losses and mark cost jointly. Floating discovery only."""

import sys

hi = 22
lo = 11.75
from pathlib import Path
import numpy as np
from itertools import product
from scipy import sparse
import cvxpy as cp

import json

from find_caps import caps

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "solo16/annulus/twelve"))
from find_flow import H, W, gang, blich, nodes, values, h as hj, b as bj


def gh(s):
    a, b = (np.exp(-np.pi * s[:, None] * nodes) @ values).T
    sign = np.sin(np.pi * s / 2) / H(s)
    return a * sign, -b * sign


def mesh(n, dense, factors):
    # For every slope, only affine breakpoints and even squared distances matter.
    T = n * dense
    A1 = np.arange(0, 4 * T + 1)
    grid = []
    for j in [0, -1, 1]:
        a, b = np.meshgrid(np.arange(n * (10 - 4), n * (hi + 4) + 1) * dense, A1)
        a = a - j * b
        sel = (a >= 10 * T) & (a <= hi * T)
        if j:
            sel &= b % dense != 0
        if j == 1:
            sel &= (2 * b) % dense != 0
        grid.append(np.c_[a[sel], b[sel]])
    r = np.arange(2 * T + 1)
    a, b = np.vstack(grid + [np.c_[8 * T + 0 * r, r]]).T
    t = [a + j * b + 4 * j * j * T for j in (-1, 0, 1)]
    ci = []
    cj = []
    weights = []
    rhs = []
    charge = []
    high = np.zeros(len(a))
    for j in [-4, -3, -2, -1, 1, 2, 3, 4]:
        v = (a + j * b + 4 * j * j * T) / T
        high += (
            (v >= (hi if abs(j) == 1 else 19.75))
            * H(v)
            * W(np.abs(8 * j + b / T) / (2 * np.sqrt(v)))
        )
    for D in product([0, 1], repeat=3):
        if not any(D):
            continue
        ok = np.ones(len(a), bool)
        for k in range(3):
            ok &= (t[k] >= lo * T) | (t[k] % (2 * T) == 0)
        for j in range(3):
            if D[j]:
                ok &= (t[j] <= hi * T) & (t[j] >= lo * T)
            else:
                ok &= (t[j] >= hi * T) | (t[j] % (2 * T) == 0)
                if j and not D[j - 1]:
                    ok &= (t[j] >= hi * T) | (t[j - 1] >= hi * T)
        loc = np.nonzero(ok)[0]
        if len(loc) == 0:
            continue
        row = np.arange(len(loc)) + sum(map(len, rhs))
        charge.append((a[loc] == 8 * T) * 1.0e-4)
        rhs.append(-0.275 * high[loc])
        for j in range(3):
            if D[j]:
                v = t[j][loc] / dense - 10 * n
                for l, f in (
                    (np.floor(v), 1 - v + np.floor(v)),
                    (np.floor(v) + 1, v - np.floor(v)),
                ):
                    z = f > 0
                    s = 10 + l[z] / n
                    ci.append(row[z])
                    cj.append(l[z])
                    w = gang(np.abs(8 * (j - 1) + b[loc[z]] / T) / (4 * np.sqrt(s)), 6)[:, ::2]
                    weights.append((H(s) * f[z])[:, None] * w * factors)
    i, j = np.concatenate(ci), np.concatenate(cj)
    z = np.vstack(weights)
    m = np.bincount(i, z[:, 0])
    out = sparse.csr_matrix(
        ((z / m[i, None]).ravel(), (np.repeat(i, 4), (j[:, None] * 4 + np.arange(4)).ravel())),
        shape=(len(m), 4 * ((hi - 10) * n + 1)),
    )
    return out, np.concatenate(rhs) / m, np.concatenate(charge) / m


def makeset(n, mod=0):
    w = np.arange(int(lo * n), hi * n + 1) / n
    out = []
    for i in [0, 1]:
        a, b = np.meshgrid(
            np.r_[np.arange(4 + i * 4, 11, 2), w], np.r_[w, hi + np.arange(1, ((23) * n) + 1) / n]
        )
        a, b = a.ravel(), b.ravel()
        u = a + 4 - b
        ok = (b >= a) & (u * u <= 16 * a)
        if i:
            ok &= (u >= -4) & (2 * a + 8 - b >= lo)
        a, b, u = a[ok], b[ok], u[ok]
        for j in [0, 1]:
            for k in [0, 1] if i else [0, 1, 2]:
                if not i and j + k == 0:
                    continue
                f = (a >= lo) if j else (a % 2 == 0)
                g = (b <= hi) if k else ((b >= hi) | (b % 2 == 0))
                A = 2 * a + 8 - b
                for r in [0, 1] if i else [j]:
                    if not r + j + k:
                        continue
                    h = (A <= hi) if r else ((A >= hi) | (A % 2 == 0))
                    loc = f & g
                    if i:
                        loc &= h
                    if not np.any(loc):
                        continue
                    out.append(
                        np.array(
                            [
                                a[loc],
                                b[loc],
                                u[loc],
                                i + u[loc] * 0,
                                j + u[loc] * 0,
                                k + u[loc] * 0,
                                r + u[loc] * 0,
                            ]
                        ).T
                    )
    return np.vstack(out).T


def bl(q, r):
    x = np.sqrt(np.clip(q, 1e-5, None))
    a = (2 - (r - x) ** 2) / (2 * r * x)
    a = np.clip(a, 0.0, 1.95)
    m = 6.5
    u = 1
    j = 0
    for k in range(4):
        j += u * a**k / ((m + 1 + k) * (m + 2 + k))
        u *= -(m - k) / (2 * (1 + k))
    return 2 ** (14 + m) / (np.pi * 3432) * x * r * a ** (m + 2) * j


def dens(a, u, i, lrs):
    return np.array([bl(a - (l - i) * u + 4 * (l - i) ** 2, r) * 4320 for l, r in lrs]).T


def mcoef(a, b, u, j, k, n, factors):
    mat = 0
    for z, t, h in [(a, u, j), (b, 8 - u, k)]:
        ix = np.where(h > 0)[0]
        l = np.rint((z[ix] - 10) * n).astype(int)
        p = gang(t[ix] / (4 * np.sqrt(z[ix])), 6)[:, ::2] * factors * (H(z[ix]) * h[ix])[:, None]
        mat = mat + sparse.csr_matrix(
            (p.ravel(), (np.repeat(ix, 4), (l[:, None] * 4 + np.arange(4)).ravel())),
            shape=(len(z), ((hi - 10) * n + 1) * 4),
        )
    return mat


def positions(m=4):
    return [
        (l, r) for l in np.arange(-1.5, 2.1, 1 / m) for r in np.r_[1.5, np.arange(2, 3.98, 1 / m)]
    ]


def odm(a, b, u, i, j, k, r, n, factors):
    m0 = len(a)
    A = np.where(i, 2 * a + 8 - b, a)
    B = np.where(i, 0, b)
    M = 0
    for z, t, h in [(A, u + 8 * i, r == 1), (B, 8 - u, (i == 0) & (k == 1))]:
        ix = np.where(h)[0]
        if len(ix) == 0:
            continue
        l = np.rint((z[ix] - 10) * n).astype(int)
        assert np.min(l) >= 0 and np.max(l) < (hi - 10) * n + 1
        p = gang(t[ix] / (4 * np.sqrt(z[ix])), 7)[:, 1::2] * factors * H(z[ix])[:, None]
        M = M + sparse.csr_matrix(
            (p.ravel(), (np.repeat(ix, 4), (l[:, None] * 4 + np.arange(4)).ravel())),
            shape=(m0, ((hi - 10) * n + 1) * 4),
        )
    return M


def search(
    K=6.0,
    ko=1.5,
    tol=0.03,
    markwt=0.36,
    n=16,
    rb=3.38,
    rho=0.71,
    top=285,
    m=4,
    nt=12,
    pat=None,
    fcost=0.0,
    fac=0.275,
):
    s = np.arange(10 * n, hi * n + 1) / n
    g = gang(np.sqrt(1 - 2 / lo), 7)
    factors = np.r_[1, np.sqrt(bj[2:7:2] * hj[1:6:2]) * g[2::2]]
    odd = np.sqrt(bj[1:8:2] * hj[0:7:2]) * g[1::2]
    mat, rhs, ch = mesh(n, 1, factors)
    full, target, cc = mesh(n, nt, factors)
    E = H(s) / (0.8 * blich(np.sqrt(s), rb) + 0.2 * blich(np.sqrt(s), 4.12))
    x = cp.Variable((len(s), 4))
    z = cp.Variable((len(s), 4))
    g1, g2 = gh(s)
    mark = cp.Variable(nonneg=True)
    f = rho * g1 + g2
    mask = s >= lo
    flat = cp.reshape(x, (len(s) * 4,), order="C")
    flat2 = cp.reshape(z, (len(s) * 4,), order="C")
    C = [
        x[mask, 0]
        >= f[mask]
        + cp.multiply(
            E[mask] / (4 * 4320),
            cp.sum(cp.square(x[mask, 1:]), axis=1) / K + cp.sum(cp.square(z[mask, :]), axis=1) / ko,
        )
        + tol,
        x[~mask, :] == 0,
        z[~mask, :] == 0,
        cp.multiply(E, x[:, 0]) <= top,
        cp.abs(x[:, 1:]) <= 200,
        cp.abs(z) <= 200,
        mat @ flat <= rhs * (fac / 0.275) + ch * mark,
    ]
    for v0 in np.where(s >= 19.75)[0]:
        x0 = np.linspace(12 / (4 * np.sqrt(s[v0])), 1, 65)
        M0 = gang(x0, 7)
        g0 = M0[:, ::2] * factors
        g1 = M0[:, 1::2] * odd
        C.extend(
            [
                g0 @ x[v0] <= 0.275 * W(2 * x0) - 0.025,
                g0 @ x[v0] + g1 @ z[v0] <= 0.55 * W(2 * x0) - 0.04,
            ]
        )
    a, b, u, i, j, k, r = makeset(n)
    lrs = positions(m) if pat is None else pat
    D = dens(a, u, i, lrs)
    M = mcoef(a, b, u, j, k, n, factors)
    F = odm(a, b, u, i, j, k, r, n, odd)
    scl = np.maximum(0.005, 1.0e5 * H(np.where(j == 1, a, np.where(k > 0, b, 2 * a + 8 - b))))
    D *= 1.0e5 / scl[:, None]
    M = sparse.diags(1.0e5 / scl) @ M
    F = sparse.diags(1.0e5 / scl) @ F
    p = cp.Variable(len(lrs), nonneg=True)
    cost = cp.sum(p)
    coefs = caps()
    center = a + 4 * i + i * u
    proj = u + 8 * i
    sol = {}
    canon = []
    for val, Cc in coefs.items():
        v0 = int(val)
        zn = np.array(Cc) / 1e4
        glob = 4 * np.sqrt(v0)
        K0 = cp.Variable(len(zn))
        sol[val] = K0
        L0 = 4320 / sum(zn)
        cost += 0.5 * (K0[0] + cp.norm(K0))
        capb = np.r_[np.linspace(-glob, v0 + 4 - lo, 270), v0 + 4 - np.arange(4, 11, 2)]
        if v0 == 4:
            capb = np.r_[capb, 8]

        def basis0(t):
            return gang(t / glob, len(zn) - 1) * np.sqrt(zn) * L0

        C.append(basis0(capb) @ K0 >= 0)
        ids = np.where((center == v0) & (i == 0))[0]
        row = basis0(proj[ids])
        KW = sparse.csr_matrix(
            (row.ravel(), (np.repeat(ids, len(zn)), np.tile(np.arange(len(zn)), len(ids)))),
            shape=(len(i), len(zn)),
        )
        canon.append(sparse.diags(1.0e5 / scl) @ KW)
    D = sparse.hstack([sparse.csr_matrix(D)] + canon, format="csr")
    costvec = cp.hstack([p] + list(sol.values()))
    smooth = cp.sum_squares(x[2:] + x[:-2] - 2 * x[1:-1]) + cp.sum_squares(
        z[2:] + z[:-2] - 2 * z[1:-1]
    )
    obj = cp.Minimize(
        cost + markwt * mark + fcost * 1.0e-6 * n * smooth + 2.0e-8 * cp.sum_squares(z)
    )
    idx = np.linspace(0, D.shape[0] - 1, 265, dtype=int)
    C.append(M[idx] @ flat + F[idx] @ flat2 <= D[idx] @ costvec)
    print("domains", D.shape[0], len(full.data), len(lrs), flush=True)
    for it in range(40):
        prob = cp.Problem(obj, C)
        prob.solve(
            solver="CLARABEL",
            tol_gap_abs=1.0e-7,
            tol_gap_rel=1.0e-7,
            tol_feas=2.0e-8,
            max_threads=1,
        )
        if x.value is None:
            print(prob.status)
            return
        R = full @ x.value.ravel() - target * (fac / 0.275) - cc * mark.value
        S = M @ x.value.ravel() + F @ z.value.ravel() - D @ costvec.value
        print(
            "it",
            it,
            prob.status,
            *map(lambda j: round(j, 6), [prob.value, cost.value, mark.value, R.max(), S.max()]),
            flush=True,
        )
        if max(R.max(), S.max()) < 0.0002:
            break
        for help0 in [0, 1]:
            q = R if not help0 else S
            z0 = np.argsort(q)[-480:]
            z0 = z0[q[z0] > 0.00008]
            if len(z0):
                C.append(
                    full[z0] @ flat <= target[z0] * (fac / 0.275) + cc[z0] * mark
                    if not help0
                    else M[z0] @ flat + F[z0] @ flat2 <= D[z0] @ costvec
                )
    print(
        "shells",
        [
            (val, round(0.5 * (K0.value[0] + np.linalg.norm(K0.value)), 5))
            for val, K0 in sol.items()
        ],
    )
    print(
        "lrs",
        [(*np.round(lrs[ii], 4), round(p.value[ii], 6)) for ii in np.where(p.value > 1.0e-5)[0]],
        flush=True,
    )
    idx = np.argsort(S)[-20:]
    print(
        np.array(
            [a[idx], b[idx], u[idx], i[idx], j[idx], k[idx], (D[idx] @ costvec.value) * scl[idx]]
        ).T.round(4)
    )
    poly = x.value * factors
    poly[:, 0] -= 0.45 * tol
    changes = np.array([0.0, 0.25, 0.5, 1.0])
    coef = np.linalg.solve(
        np.vander(changes, 4, increasing=True), gang(np.sqrt(changes), 6)[:, ::2]
    )
    mon = (poly @ coef.T) * (4 / s[:, None]) ** np.arange(4)
    h = np.array([0.05, 0.25, 0.5, 1.0])
    c2 = np.linalg.solve(
        np.vander(h, 4, increasing=True), gang(np.sqrt(h), 7)[:, 1::2] / np.sqrt(h[:, None])
    )
    mon2 = (z.value * odd @ c2.T) * (4 / s[:, None]) ** (np.arange(4) + 0.5)
    return dict(
        shells={v: k0.value.tolist() for v, k0 in sol.items()},
        n=n,
        denom=10**17,
        rows=np.rint(mon * H(s)[:, None] * 1.0e17).astype(int).tolist(),
        odd=np.rint(mon2 * H(s)[:, None] * 1.0e17).astype(int).tolist(),
        lp=[(*lrs[ii], p.value[ii]) for ii in np.where(p.value > 1.0e-8)[0]],
    )


if __name__ == "__main__":
    out = search(
        K=5.8,
        ko=1.65,
        tol=0.035,
        markwt=0.148,
        m=4,
        n=16,
        fcost=0.002,
        fac=0.275,
        rho=0.71,
        top=395.0,
    )
    if out:
        Path(sys.argv[1]).write_text(
            json.dumps({k: out[k] for k in ("n", "denom", "rows", "odd")}) + "\n"
        )
