"""Optimize the endpoint losses and mark cost jointly. Floating discovery only."""

import sys
from pathlib import Path
import numpy as np
from itertools import product
from scipy import sparse
import cvxpy as cp

import json

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "twelve"))
from find_flow import H, W, gang, blich, nodes, values, h as hj, b as bj


def gh(s):
    a, b = (np.exp(-np.pi * s[:, None] * nodes) @ values).T
    sign = np.sin(np.pi * s / 2) / H(s)
    return a * sign, -b * sign


def mesh(n, dense, factors, lo=10):
    # For every slope, only affine breakpoints and even squared distances matter.
    T = n * dense
    A1 = np.arange(0, 4 * T + 1)
    grid = []
    for j in [0, -1, 1]:
        a, b = np.meshgrid(np.arange(n * (10 - 4), n * (16 + 4) + 1) * dense, A1)
        a = a - j * b
        sel = (a >= 10 * T) & (a <= 16 * T)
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
    for j in [-3, -2, -1, 1, 2, 3]:
        v = (a + j * b + 4 * j * j * T) / T
        high += (v >= 16) * H(v) * W(np.abs(8 * j + b / T) / (2 * np.sqrt(v)))
    for D in product([0, 1], repeat=3):
        if not any(D):
            continue
        ok = np.ones(len(a), bool)
        if lo > 10:
            for k in range(3):
                ok &= (t[k] >= lo * T) | (t[k] % (2 * T) == 0)
        for j in range(3):
            if D[j]:
                ok &= (t[j] <= 16 * T) & (t[j] >= lo * T)
            else:
                ok &= (t[j] >= 16 * T) | (t[j] % (2 * T) == 0)
                if j and not D[j - 1]:
                    ok &= (t[j] >= 16 * T) | (t[j - 1] >= 16 * T)
        loc = np.nonzero(ok)[0]
        if len(loc) == 0:
            continue
        row = np.arange(len(loc)) + sum(map(len, rhs))
        charge.append((a[loc] == 8 * T) * 1.0e-4)
        rhs.append(-0.275 * high[loc])
        if lo > 10:
            for k in range(3):
                ok &= (t[k] >= lo * T) | (t[k] % (2 * T) == 0)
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
        shape=(len(m), 4 * (6 * n + 1)),
    )
    return out, np.concatenate(rhs) / m, np.concatenate(charge) / m


def cap(t, r):
    return 2160 * np.nan_to_num(blich(np.sqrt(t), r))


def find(K=6.0, tol=0.061, markwt=1.35, n=16, rb=3.38, rho=0.71, top=3350, lo=10):
    s = np.arange(10 * n, 16 * n + 1) / n
    g = gang(np.sqrt(4 / 5), 6)[2::2]
    factors = np.r_[1, np.sqrt(bj[2:7:2] * hj[1:6:2]) * g]
    mat, rhs, ch = mesh(n, 1, factors, lo)
    full, target, cc = mesh(n, 16, factors, lo)
    E = H(s) / blich(np.sqrt(s), rb)
    x = cp.Variable((len(s), 4))
    a, b = gh(s)
    r = np.array([1.35, 1.8, 2.1, 2.35, 2.6, 2.9])
    l = cp.Variable(3, nonneg=True)
    near = cp.Variable(2, nonneg=True)
    far = cp.Variable(len(r), nonneg=True)
    mark = cp.Variable(nonneg=True)
    qfar = near[0] + 2 * near[1]
    f = rho * a + b
    if lo > 10:
        low = [
            x[s >= lo, 0]
            >= f[s >= lo]
            + cp.multiply(E[s >= lo] / (4 * K * 4320), cp.sum(cp.square(x[s >= lo, 1:]), axis=1))
            + tol,
            x[s < lo, :] == 0,
        ]
    else:
        low = [
            x[:, 0]
            >= f + cp.multiply(E / (4 * K * 4320), cp.sum(cp.square(x[:, 1:]), axis=1)) + tol
        ]
    C = [
        *low,
        cp.multiply(E, x[:, 0]) <= top,
        cp.abs(x[:, 1:]) <= 500,
    ]

    def row(j, d, scale=1.0):
        w = (
            gang((s[j] + 4 - d) / (4 * np.sqrt(s[j])), 6)[:, ::2]
            * factors
            * (H(s[j]) * scale)[:, None]
        )
        return cp.sum(cp.multiply(w, x[j]), axis=1)

    for i, lev in enumerate([4, 6, 8]):
        j = np.where(s >= (12 if lev == 4 else 10))[0]
        C.append(row(j, lev, [100, 100, 10000][i]) <= l[i])
    z, u = np.meshgrid(np.arange(len(s)), np.linspace(0, 4, 13))
    j = z.ravel()
    C.append(row(j, s[j] + 4 - u.ravel(), 1 / cap(s[j], 3.25)) <= near[0])
    j, k = np.where(s[:, None] >= s[None, :])
    C.append(row(j, s[k], 1 / cap(s[k], 3.25)) <= near[1])
    v = np.r_[1.35, np.arange(1.5, 16.0, 0.15)]
    j, k = np.where(s[:, None] >= v[None, :])
    t = v[k]
    scale = 1.0 / (cap(s[j], 3.25) + cap(t, 1.35) * 0.1 + cap(t, 2.1) + cap(t, 2.6) * 0.2)
    C.append(
        row(j, t, scale)
        <= cp.multiply(cap(s[j], 3.25) * scale, qfar) + (scale[:, None] * cap(t[:, None], r)) @ far
    )
    flat = cp.reshape(x, (len(s) * 4,), order="C")
    C.append(mat @ flat <= rhs + ch * mark)
    cost = (
        (l @ np.array([2 * 4320.0 / 100, 2 * 132000.0 / 100, 3 * 1210000.0 / 1.0e4])) / 4320
        + (near[0] + 1.5 * near[1] + 0.5 * cp.sum(far))
        + 0.173
    )
    obj = cp.Minimize(
        cost + markwt * mark / 3.1 + 2.0e-6 * n * cp.sum_squares(x[2:] + x[:-2] - 2 * x[1:-1])
    )
    for i in range(32):
        p = cp.Problem(obj, C)
        sol = p.solve(
            solver="CLARABEL",
            tol_gap_abs=1.0e-7,
            tol_gap_rel=1.0e-7,
            tol_feas=2.0e-8,
            max_threads=1,
        )
        if x.value is None:
            print("fail", p.status, flush=True)
            return
        residual = full @ x.value.ravel() - target - cc * mark.value
        print(
            "iteration",
            i,
            round(sol, 5),
            round(float(cost.value), 5),
            round(float(mark.value), 4),
            np.round(l.value, 4),
            np.round(near.value, 4),
            np.round(far.value, 4),
            round(residual.max(), 5),
            flush=True,
        )
        if residual.max() < 0.001:
            break
        z = np.argpartition(residual, -450)[-450:]
        z = np.sort(z[residual[z] > 0.00025])
        C.append(full[z] @ flat <= target[z] + cc[z] * mark)
    poly = x.value * factors
    poly[:, 0] -= 0.45 * tol
    changes = np.array([0.0, 0.25, 0.5, 1.0])
    coef = np.linalg.solve(
        np.vander(changes, 4, increasing=True), gang(np.sqrt(changes), 6)[:, ::2]
    )
    mon = (poly @ coef.T) * (4 / s[:, None]) ** np.arange(4)
    return dict(n=n, denom=10**12, rows=np.rint(mon * H(s)[:, None] * 1.0e12).astype(int).tolist())


if __name__ == "__main__":
    ans = find()
    assert ans is not None
    Path("lines.json").write_text(json.dumps(ans) + "\n")
