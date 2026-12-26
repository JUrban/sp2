"""Generate harmonic plus mixed-shell certificates. Optional, requires SciPy."""
from collections import defaultdict
from pathlib import Path
import json
import numpy as np
from scipy.optimize import linprog
from split_check import mixed_cut, intersection, prove
from split_generate import model2, gs
from math import comb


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
    base = -mat.toarray()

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
            if stage:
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
    table = {t: search(t) for t in (8, 16)}
    Path(__file__).with_name("empty.json").write_text(json.dumps(table, separators=(",", ":"))+"\n")
