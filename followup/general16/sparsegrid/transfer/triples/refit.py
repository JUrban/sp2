"""Optional linear programs to find the covers in tables.xz. Use check.py for proof."""

import numpy as np
from itertools import product, permutations, combinations

import sys
from scipy import sparse
from scipy.optimize import linprog
import warnings

E = 2 * np.r_[np.eye(4, dtype=int), -np.eye(4, dtype=int)]
sign = np.array(list(product([1, -1], repeat=4)), int)
F = np.stack([E, sign[sign.prod(1) > 0], sign[sign.prod(1) < 0]])
patt = {tuple(row): j for mat in F for j, row in enumerate(mat)}
roots = np.zeros((384, 3, 4), int)


def num(i, j, a, b):
    return ((2 * i + ((j - i) % 3 - 1)) * 8 + a) * 8 + b


data = []
for i in range(3):
    for h in range(2):
        j = (i + 1 + h) % 3
        for a, b in product(range(8), repeat=2):
            r = num(i, j, a, b)
            assert r == len(data)
            roots[r, i] = E[a]
            roots[r, j] = F[h + 1, b]
            data.append((i, j, a, b))
B = roots.reshape(384, -1) @ roots.reshape(384, -1).T
good = B <= 0


def group(flip):
    S = []
    for p, s in product(permutations(range(4)), F[flip + 1]):
        a = F[:, :, p] * s
        S.append([[patt[tuple(t)] for t in row] for row in a])
    return np.array(S, np.int16)


G = [group(0), group(1)]


def generate():
    for d in [(1, 2, 0), (1, 0, 0)]:
        X = [[num(i, j, 0, b) for b in range(8)] for i, j in enumerate(d)]
        reduced = set()
        for r in product(*X):
            if any(not good[i, j] for i, j in combinations(r, 2)):
                continue
            r = list(r)
            for i in range(3):
                g = G[0]
                g = g[g[:, 0, 0] == 0]
                for j in range(3):
                    if d[j] != i:
                        continue
                    k = 1 + (r[j] // 64) % 2
                    t = g[:, k, r[j] % 8]
                    r[j] += int(t.min()) - r[j] % 8
                    g = g[t == t.min()]
            reduced.add(tuple(r))
        yield from sorted(reduced)


def subgroup(seed):
    out = []
    for i in range(3):
        g = G[0]
        g = g[g[:, 0, 0] == 0]
        for r in seed:
            a, b, u, v = data[r]
            if b == i:
                g = g[g[:, 1 + (r // 64) % 2, v] == v]
        out.append(g)
    return out


def cap(seed):
    im = np.flatnonzero(good[list(seed)].all(0))
    k = len(im)
    g = subgroup(seed)
    m = np.array(list(product(*g)), dtype=np.int16)
    acts = []
    for r0 in im:
        i, j, a, b = data[r0]
        u = m[:, i, 0, a]
        v = m[:, j, 1 + (r0 // 64) % 2, b]
        r = num(i, j, u, v)
        acts.append(np.searchsorted(im, r))
    y = np.stack(acts, axis=1)
    assert np.all(np.sort(y, axis=1) == np.arange(k))
    print(seed, "stabilizer", len(m), "pool", k, file=sys.stderr, flush=True)
    for j, rx in enumerate(seed):
        assert rx // 128 == j
    masks = [sum(1 << int(j) for j in np.flatnonzero(row)) for row in good[np.ix_(im, im)]]

    # A smaller image of any prefix forces a smaller image of the whole list.
    def gen(t, bits):
        key = min(tuple(sorted(x)) for x in y[:, t]) if t else ()
        if t == key:
            yield tuple(seed) + tuple(int(im[i]) for i in t)
        else:
            return
        while bits:
            first = bits & -bits
            i = first.bit_length() - 1
            bits -= first
            yield from gen(t + (i,), bits & masks[i])

    yield from gen((), (1 << k) - 1)


def easy(r):
    q = np.zeros((3, 3), int)
    for z in r:
        i, j, a, b = data[z]
        q[i, j] += 1
    # allowed budget for pairs touching exactly one common position and not both tails there
    c = 0
    allow = 100
    for i in range(3):
        u, v = (i + 1) % 3, (i + 2) % 3
        c += q[u, i] * q[v, i] + q[i, u] * q[v, i] + q[i, v] * q[u, i]
        allow = min(allow, 8 * (q[i, u] + q[i, v]) + q[u, i] * q[v, i])
    return c, allow


warnings.filterwarnings("ignore", message="Unrecognized options detected:")
grid = np.array(list(product(range(8), repeat=3)))
Y = E[grid]
A = Y.reshape(512, -1) @ roots.reshape(384, -1).T > 2
rows = []
for i in range(3):
    b, c = (i + 1) % 3, (i + 2) % 3
    for u, v in product(range(8), repeat=2):
        ix = np.flatnonzero((grid[:, b] == u) & (grid[:, c] == v))
        for k in range(16):
            rows.append(ix[np.arange(4) + 4 * (k >> np.arange(4) & 1)])
rows = np.array(rows)
H = sparse.csr_matrix(
    (np.ones(rows.size), (np.repeat(np.arange(len(rows)), 4), rows.ravel())), (len(rows), 512)
)


def fit(r):
    c, allow = easy(r)
    T = 128 - 8 * len(r) + c
    im = np.where(~A[:, r].any(1))[0]
    K = H[:, im]
    ids = np.flatnonzero(K.getnnz(axis=1) > 0)
    res = linprog(
        np.ones(len(ids)),
        A_ub=-K[ids].T,
        b_ub=-np.ones(len(im)),
        method="highs-ipm",
        options={"threads": 1, "ipm_optimality_tolerance": 1.0e-8},
    )
    assert res.success
    idx = ids[res.x > 1.0e-8]
    val = res.x[res.x > 1.0e-8]
    den = 10000
    L = np.ceil(val * den).astype(np.int64)
    if L.sum() >= T * den or (K[idx].T @ L).min() < den:
        raise ValueError((r, res.fun))
    print(len(r), *r, den, len(L), *np.c_[idx, L].ravel())


if __name__ == "__main__":
    items = [r for s in generate() for r in cap(s)]
    for op in [lambda c, e: c < e, lambda c, e: c == e]:
        seq = [r for r in items if op(*easy(r))]
        for i in sorted(range(len(seq)), key=str):
            fit(seq[i])
