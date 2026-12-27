import sys
from pathlib import Path
import numpy as np
from itertools import product
from scipy import sparse
import cvxpy as cp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "twelve"))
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
    high = np.zeros(len(a))
    for j in [-3, -2, -1, 1, 2, 3]:
        v = (a + j * b + 4 * j * j * T) / T
        high += (v >= 16) * H(v) * W(np.abs(8 * j + b / T) / (2 * np.sqrt(v)))
    for D in product([0, 1], repeat=3):
        if not any(D):
            continue
        ok = np.ones(len(a), bool)
        for j in range(3):
            if D[j]:
                ok &= (t[j] <= 16 * T) & (t[j] >= 10 * T)
            else:
                ok &= (t[j] >= 16 * T) | (t[j] % (2 * T) == 0)
                if j and not D[j - 1]:
                    ok &= (t[j] >= 16 * T) | (t[j - 1] >= 16 * T)
        loc = np.nonzero(ok)[0]
        if len(loc) == 0:
            continue
        row = np.arange(len(loc)) + sum(map(len, rhs))
        rhs.append((a[loc] == 8 * T) * 0.00031 - 0.275 * high[loc])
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
    return out, np.concatenate(rhs) / m


def find(n=16):
    s = np.arange(10 * n, 16 * n + 1) / n
    g = gang(np.sqrt(4 / 5), 6)[2::2]
    factors = np.r_[1, np.sqrt(bj[2:7:2] * hj[1:6:2]) * g]
    mat, rhs = mesh(n, 1, factors)
    full, target = mesh(n, 16, factors)
    E = H(s) / blich(np.sqrt(s), 3.38)
    x = cp.Variable((len(s), 4))
    k = cp.Variable()
    a, b = gh(s)
    f = 0.71 * a + b
    C = [
        x[:, 0] >= f + cp.multiply(E / (24 * 4320), cp.sum(cp.square(x[:, 1:]), axis=1)) + k,
        cp.multiply(E, x[:, 0]) <= 5100,
        cp.abs(x[:, 1:]) <= 500,
    ]
    C.append(mat @ cp.reshape(x, (len(s) * 4,), order="C") <= rhs)
    obj = cp.Maximize(k - 2.0e-6 * n * cp.sum_squares(x[2:] + x[:-2] - 2 * x[1:-1]))

    for i in range(32):
        p = cp.Problem(obj, C)
        p.solve(
            solver="CLARABEL",
            tol_gap_abs=1.0e-8,
            tol_feas=1.0e-8,
            tol_gap_rel=1.0e-7,
            max_threads=1,
        )
        residual = full @ x.value.ravel() - target
        print(
            "iteration",
            i,
            "constraints",
            len(rhs),
            "margin",
            k.value,
            "residual",
            residual.max(),
            flush=True,
        )
        if residual.max() < 0.002:
            break
        z = np.argpartition(residual, -400)[-400:]
        z = np.sort(z[residual[z] > 0.0008])
        C.append(full[z] @ cp.reshape(x, (len(s) * 4,), order="C") <= target[z])
    assert k.value > 0.08 and residual.max() < 0.002
    poly = x.value * factors
    poly[:, 0] -= 0.45 * k.value
    changes = np.array([0.0, 0.25, 0.5, 1.0])
    coef = np.linalg.solve(
        np.vander(changes, 4, increasing=True), gang(np.sqrt(changes), 6)[:, ::2]
    )
    mon = (poly @ coef.T) * (4 / s[:, None]) ** np.arange(4)
    return dict(n=n, denom=10**12, rows=np.rint(mon * H(s)[:, None] * 1.0e12).astype(int).tolist())


if __name__ == "__main__":
    import json

    ans = find()
    Path("lines.json").write_text(json.dumps(ans) + "\n")
