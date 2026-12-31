"""Numerical search for the supplementary and coupled root inequalities."""

from pathlib import Path
import json, lzma, sys
from math import ceil
import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from search8 import pool, reps, table, scale, search
from scipy.sparse import csr_matrix


def prod(n=2, gamma=3, big=False):
    k = 4
    b = list(reps(4))[n]
    a, c, d, V = table(k, b)
    N = len(d)
    v, np0, w = pool(big)
    # orbit compression for identical pairs
    R = np.arange(N * N).reshape(N, N)
    ok = (c[:, None] + c[None, :] + gamma) % 8 <= 4
    u, vv = np.unique(np.minimum(R, R.T), return_inverse=True)
    vv = vv.reshape(N, N)
    target = np.bincount(vv.ravel(), weights=(d[:, None] * d[None, :]).ravel())
    good = ok.ravel()[u]
    G = []
    rows = []
    for t in range(50):
        x = np.zeros(len(target))
        if t:
            opt = linprog(
                -target[good] / (256 * 16 * k * k),
                csr_matrix(np.array(G)[:, good]),
                np.full(len(G), 16.0),
                bounds=(0, None),
                method="highs-ds",
            )
            assert opt.success
            x[good] = opt.x
            print(t, len(G), -opt.fun, flush=True)
            if -opt.fun < 0.779:
                break
        else:
            x[good] = 2
        old = len(G)
        y = x[vv]
        # peak memory controlled by repeated columns over phase classes
        for u0 in range(0, N, 2):
            ii = np.arange(u0, min(N, u0 + 2))
            phy = y[ii, :]
            pay = (w @ phy[:, V].reshape(-1, 240).T).reshape(len(w), len(ii), N) + 16 * phy
            I, J = pay.max(0), pay.argmax(0)
            for hh, i in zip(*np.where(I > 16.000001)):
                h = ii[hh]
                j = J[hh, i]
                row = np.bincount(vv[h, V[i]], w[j], minlength=len(target))
                row[vv[h, i]] += 16
                G.append(row)
                rows.append((h, i, j))
        if old == len(G):
            break
    print(n, gamma, -opt.fun, flush=True)
    assert -opt.fun < 0.779
    cert = []
    for val, (h, i, j) in zip(-opt.ineqlin.marginals * (256 * 16 * k * k), rows):
        if val < 1e-14:
            continue
        proj = int(j < np0)
        den = int(v[j] @ v[j]) if proj else 1
        pay = int(ceil(val * scale / den) + 2)
        cert.append([int(a[h]), int(c[h]), int(a[i]), int(c[i]), proj, v[j].tolist(), pay])
    return cert


def read_old():
    with lzma.open(Path(__file__).resolve().parents[1] / "eight.json.xz", "rt") as f:
        return json.load(f)


def cost(k, rows):
    return sum((sum(x * x for x in v) if proj else 1) * pay for a, p, proj, v, pay in rows) / (
        k * scale
    )


def extra(k, b, sh, rows):
    j = cost(k, rows)
    return j >= 0.769


if __name__ == "__main__":
    if sys.argv[1] == "joint":
        obj = prod(big=True)
    elif sys.argv[1] == "update":
        pool(False)
        obj = []
        index, num = map(int, sys.argv[3:5]) if len(sys.argv) > 3 else (0, 1)
        for k, b, sh, rows in read_old()[index::num]:
            if extra(k, b, sh, rows):
                obj.append(search(k, np.array(b), sh, k == 4, 0.769))
    elif sys.argv[1] == "combine":
        obj = []
        for f in sys.argv[3:]:
            with lzma.open(f, "rt") as data:
                obj.extend(json.load(data))
        obj.sort()
    else:
        raise ValueError(sys.argv[1])
    with lzma.open(sys.argv[2], "wt") as f:
        json.dump(obj, f, separators=(",", ":"))
