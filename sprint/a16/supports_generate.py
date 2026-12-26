"""Optional solver for the t=24 label-support certificates."""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import linprog
from supports_check import K, automorphisms, sites, bound, full, maximal_splits


def search(mask, target):
    s = sites(mask)
    n = len(s)
    group = automorphisms(s)
    seen, pairs, matrices = set(), [], []
    for i in range(n):
        for j in range(n):
            if (i, j) in seen:
                continue
            orb = {(g[i], g[j]) for g in group} | {(g[j], g[i]) for g in group}
            seen.update(orb)
            mat = np.array([[int((u, v) in orb) for v in range(n)] for u in range(n)])/len(orb)
            for w in range(25):
                d = w+(s[i] ^ s[j]).bit_count()
                if d == 0 or (d % 2 == 0 and d >= 8):
                    pairs.append((i, j, w))
                    matrices.append(mat)
    M = np.array(matrices)
    kh = np.array([[K(24, p, w) for i, j, w in pairs] for p in range(13)])
    diag = np.array([i == j and w == 0 for i, j, w in pairs])
    vectors, rows = [], []

    def add(p, x):
        x = np.round(x*10**7)
        vectors.append((p, [int(y) for y in x]))
        rows.append(np.einsum("iab,a,b->i", M, x/10**7, x/10**7)*kh[p])

    for j in range(13):
        for p in range(16):
            add(j, np.array([(-1)**((p & z).bit_count()) for z in s]))
        for i, x in enumerate(np.eye(n)):
            add(j, x)
            for y in np.eye(n)[:i]:
                add(j, x-y)
    for it in range(30):
        B = np.array(rows)
        scale = 1/np.maximum(np.max(abs(B), axis=1), 1)**.7
        r = linprog(-np.ones(len(pairs)), -B*scale[:, None], np.zeros(len(rows)),
                    diag[None], [1], options={"threads": 1})
        assert r.success
        data = [[j, round(-z*h*10**18), x]
                for (j, x), z, h in zip(vectors, r.ineqlin.marginals, scale) if z < 0]
        if -r.fun <= target and bound(mask, data) <= target:
            print(mask, len(data), bound(mask, data), flush=True)
            return data
        for j in range(13):
            D = np.einsum("iab,i->ab", M, r.x*kh[j])
            ev, vec = np.linalg.eigh(D)
            for d, x in zip(ev, vec.T):
                if d < -1.e-6*max(1, np.amax(abs(D))):
                    add(j, x)
    raise RuntimeError((mask, target, -r.fun))


if __name__ == "__main__":
    targets = {6015: 26448, 831: 24576, 1647: 21400, 287: 20480, 407: 17500,
               279: 14000, 126: 16384, 5736: 22000, 1633: 17500, 386: 11100,
               390: 14100, 1632: 14600, 22: 10740, 6: 7490, 105: 13660,
               7: 8880, 30: 12500, 3: 6480, 61: 18000, 406: 17700, 1641: 21000, 278: 13660}
    out = {}
    for mask, target in targets.items():
        out[mask] = search(mask, target)
        Path(__file__).with_name("supports.json").write_text(json.dumps(out, separators=(",", ":"))+"\n")
