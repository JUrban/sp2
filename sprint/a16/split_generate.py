"""Generate harmonic plus mixed-shell certificates. Optional, requires SciPy."""
from collections import defaultdict
from pathlib import Path
import json
import numpy as np
from scipy.optimize import linprog
from split_check import mixed_cut, intersection, prove
from split_check import K
from math import comb


def model2(t, ratios):
    k = 28-t
    same = [(i, j) for i in range(t+1) for j in range(k+1)
            if i+j == 0 or (i+j >= 8 and (i+j) % 2 == 0)]
    other = [j for j in range(k+1) if t+4*j >= 32]
    rows, meta = [], []
    for p in range(t+1):
        for q in range(k+1):
            if p > t-p or (p*2 == t and 2*q > k) or p == q == 0:
                continue
            a = np.array([K(t, p, i)*K(k, q, j) for i, j in same])
            c = np.array([K(k, q, j) for j in other])
            terms = [(1, 0), (0, 1)]
            if p == 0:
                terms += [(x, y*s) for x, y in ratios for s in [-1, 1]]
            for x, y in terms:
                h = 1/(np.sqrt(a[0])*max(x, abs(y))**2)
                rows.append(np.r_[x*x*h*a, y*y*h*a, 2*x*y*h*c])
                meta.append((p, q, x, y, h))
    E = np.zeros((3, len(rows[0])))
    E[0, :len(same)] = 1
    E[1, len(same):2*len(same)] = 1
    E[2, 2*len(same):] = 1
    return np.array(rows), E, len(same), meta


gs = [(1, 1), (2, 1), (3, 1), (4, 1), (3, 2), (4, 3), (8, 1), (16, 1), (6, 1), (5, 2)]


def search(t):
    k = 28-t
    r = (32-t)//8
    mat, E, N, meta = model2(t, gs[:10]+[(1, 2), (1, 3), (1, 4), (1, 8), (2, 3)])
    jj = [j for i in range(t+1) for j in range(k+1)
          if (i+j == 0 or i+j >= 8) and (i+j) % 2 == 0]
    kk = [j for j in range(k+1) if t+4*j >= 32]
    mean = np.array([comb(k, i) for i in range(r)])
    cov = np.array([[[intersection(k, j, a, b) for b in range(r)]
                     for a in range(r)] for j in jj])
    if t == 20:
        mean = np.array([8])
        cov = np.array([[[8 if j == 0 else int(j == 1)]] for j in jj])
    base = mat

    def cert(u, hi):
        v = 32768-u
        c = np.zeros(base.shape[1])
        c[0], c[N] = u/32768, v/32768
        fixed = np.r_[E, np.eye(base.shape[1])[0, None]*(u/v)-np.eye(base.shape[1])[N, None]]
        A = base
        for stage in range(2):
            res = linprog(c, -A, np.zeros(len(A)), fixed, [32768]*3+[0], options={"threads": 1})
            assert res.success
            if res.fun > 2.00001:
                break
            if stage or t == 12:
                return None
            weights = []
            for s in range(2):
                counts = res.x[s*N:(s+1)*N]/32768
                w = np.linalg.solve(np.einsum("iab,i->ab", cov, counts), mean)
                weights.append([round(1000*float(x)) for x in w])
            rows, factor = mixed_cut(t, hi, weights)
            row = np.array([rows[i][j] for i, J in enumerate([jj, jj, kk]) for j in J],
                           dtype=float)/factor
            scale = np.linalg.norm(row)**(-.8)
            A = np.r_[base, row[None]*scale]

        d = defaultdict(lambda: [0, 0, 0])
        for (p, q, x, y, h), z in zip(meta, res.ineqlin.marginals):
            val = round(-z*h*10**19)
            if val > 0:
                d[p, q][0] += val*x*x
                d[p, q][1] += val*y*y
                d[p, q][2] += val*x*y
        data = [[p, q, *w] for (p, q), w in sorted(d.items())]
        extra = [round(-res.ineqlin.marginals[-1]*scale*10**19), weights] if stage else None
        return prove(t, data, hi, extra), data, extra

    out = []
    lo = 16384
    while lo <= 32206:
        hi = min(lo+3200, 32206)
        while True:
            result = cert((lo+hi)//2, hi)
            if result and result[0](lo) and result[0](hi):
                break
            assert hi > lo
            hi = (lo+hi)//2
        print(t, lo, hi, result[-1], flush=True)
        out.append([hi, *result[1:]])
        lo = hi+1
    return out


if __name__ == "__main__":
    table = {t: search(t) for t in (8, 12, 16, 20)}
    Path(__file__).with_name("split.json").write_text(json.dumps(table, separators=(",", ":"))+"\n")
