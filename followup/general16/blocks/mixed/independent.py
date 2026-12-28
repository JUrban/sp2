"""Independent check on ordered blocks, with actual binary words and full alternating tensors."""

from collections import Counter
import json, lzma, sys
from fractions import Fraction
from itertools import product, permutations, combinations, combinations_with_replacement
from math import prod
from functools import lru_cache
from pathlib import Path
import numpy as np
from flint import fmpz_mat

root = Path(__file__).parent
sys.path.insert(0, str(root.parent / "last"))
from cross import one, words, pairmat

if not __debug__:
    raise RuntimeError("Assertions required")


def indices(D, n):
    if n == 1:
        for i, k in enumerate(D):
            yield (i,), np.arange(k), np.ones(k, int), 1
        return
    assert n == 2
    for i, j in reversed(list(combinations_with_replacement(range(len(D)), 2))):
        k, l = D[i], D[j]
        if i != j:
            yield (i, j), np.arange(k * l), np.ones(k * l, int), 1
            continue
        for sign in [1, -1]:
            if k == 1 and sign < 0:
                continue
            # Map an ordered tensor row to its symmetric or alternating compression.
            pairs = list((combinations if sign < 0 else combinations_with_replacement)(range(k), 2))
            table = {v: i for i, v in enumerate(pairs)}
            ix = []
            sx = []
            for a, b in product(range(k), repeat=2):
                v = tuple(sorted((a, b)))
                ix.append(table.get(v, 0))
                sx.append(0 if v not in table else 1 if a <= b else sign)
            yield (i, j), np.array(ix), np.array(sx), 1 if sign == 1 else 2


def assemble(sizes, tests, inp):
    m0 = [len(data[0]) for data in inp]
    Z = np.zeros((*m0, 2), object)
    options = [list(indices(inp[sizes.index(k)][1], n)) for k, n in Counter(sizes).items()]
    tests = iter(tests)
    for choice in product(*options):
        addr = np.zeros(1, int)
        signs = np.ones(1, int)
        scale = 4
        codes = ()
        for c, h, u, k in choice:
            codes += c
            addr = (addr[:, None] * (h.max() + 1) + h[None, :]).ravel()
            signs = np.kron(signs, u)
            scale //= k
        assert scale > 0
        d = tuple(s[1][k] for s, k in zip(inp, codes))
        J = tuple(s[2][k] for s, k in zip(inp, codes))
        for i, X in enumerate(next(tests)):
            if not X:
                continue
            assert all(len(v) == addr.max() + 1 and all(type(z) == int for z in v) for v in X)
            H = fmpz_mat(X)
            A = np.array((H.transpose() * H).tolist(), object)
            v = np.frompyfunc(int, 1, 1)(A)[np.ix_(addr, addr)] * (
                scale * np.outer(signs, signs)
            ).astype(object)
            W = v.reshape(d + d).transpose(0, 4, 1, 5, 2, 6, 3, 7).reshape(tuple(k * k for k in d))
            Z[J + (i,)] += W
    assert next(tests, None) is None
    print("Uncompressed dimensions", m0, flush=True)
    for a, data in enumerate(inp):
        T = data[3]
        Y = Z.swapaxes(0, a)
        W = np.zeros_like(Y)
        for t in range(len(T)):
            for h in np.flatnonzero(T[t]):
                W[t] += int(T[t, h]) * Y[h]
        Z = W.swapaxes(0, a)
        del W, Y
    return Z.reshape(-1, 2)


def run(fn):
    with lzma.open(fn, "rt") as f:
        data = json.load(f)
    h = data["coefficient"]
    F = data["fourier"]
    L = data["phi"]
    sizes = data["blocks"]
    assert len(sizes) == 4 and sizes == sorted(sizes) and sum(sizes) == 16
    assert min(F) >= 0 and h > 0 and all(type(x) == int for x in F + L + [h])
    inp = [one(k) for k in sizes]
    Z = assemble(sizes, data["tests"], inp)
    print("Computed two full tensors", len(Z), flush=True)
    shape = tuple(len(a[0]) for a in inp)
    d = tuple(k + 2 for k in sizes)
    pairs = list(product(*(range(k) for k in d)))
    swaps = [p for p in permutations(range(4)) if tuple(sizes[i] for i in p) == tuple(sizes)]
    least = [min(tuple(t[i] for i in p) for p in swaps) for t in pairs]
    reps = sorted(set(least))
    assert len(F) == len(L) == len(reps)
    lookup = {t: i for i, t in enumerate(reps)}
    canonical = np.array([lookup[t] for t in least])
    freq = [words(k) for k in sizes]
    m = Counter()
    for i, t in zip(canonical, pairs):
        m[i] += prod(int(freq[j][a]) for j, a in enumerate(t))
    assert sum(m.values()) == 1 << 20
    S = np.array([sum(4 * i if i <= k else k for k, i in zip(sizes, t)) for t in reps])
    tri = [np.array([a for a, w in pts]) for pts, *_ in inp]
    weights = [np.array([w for a, w in pts]) for pts, *_ in inp]
    updates = []
    for p in permutations(range(3)):
        u = []
        for T in tri:
            ids = {tuple(t): i for i, t in enumerate(T)}
            u.append(np.array([ids[tuple(t[list(p)])] for t in T]))
        updates.append(u)
    sums = np.zeros(len(reps), object)
    pending = np.zeros(len(Z), object)
    volume = np.zeros(len(Z), np.int64)
    L = np.array(L, object)
    for lo in range(0, len(Z), 100000):
        stop = min(len(Z), lo + 100000)
        idx = np.unravel_index(np.arange(lo, stop), shape)
        T = np.stack(
            [
                canonical[np.ravel_multi_index(tuple(A[t, i] for A, t in zip(tri, idx)), d)]
                for i in range(3)
            ]
        )
        U, V = Z[lo:stop].T
        W = U - V
        np.add.at(sums, T[2], V)
        diag = T.min(0) == 0
        np.add.at(sums, T[:, diag].max(0), W[diag])
        valid = (S[T] >= 16).all(0)
        if not valid.any():
            continue
        pos = tuple(v[valid] for v in idx)
        w = prod(c[t] for c, t in zip(weights, pos))
        orbit = np.zeros(len(w), int)
        for a in updates:
            rows = tuple(g[j] for g, j in zip(a, pos))
            for p in swaps:
                np.maximum(orbit, np.ravel_multi_index(tuple(rows[i] for i in p), shape), out=orbit)
        np.add.at(pending, orbit, W[valid] - 4 * L[T[2, valid]] * w.astype(object))
        np.add.at(volume, orbit, w)
    cells = np.flatnonzero(volume)
    delta = max(Fraction(pending[j], 4 * int(volume[j])) for j in cells)
    print("group count", len(cells), "correction", delta, flush=True)
    Y = np.zeros(d, object)
    for t, y in zip(reps, F):
        for p in swaps:
            Y[tuple(t[i] for i in p)] += y
    for k in sizes:
        Y = np.tensordot(Y, pairmat(k), axes=(0, 0))
    assert all(Y[t] == Y[u] for t, u in zip(pairs, least))
    odd = sizes == [2, 2, 6, 6]
    slope = max(
        Fraction(sums[i], 4 * m[i])
        + 4094 * (L[i] + delta)
        + Y[t]
        + h * int(S[i] % (8 if odd else 4) != 0)
        for i, t in enumerate(reps)
        if S[i] >= 16
    )
    cost = (Fraction(sums[0], 4) + Y[reps[0]] + 4095 * slope) / h
    print("exact mean bound", cost)
    print("ceiling times 10^9", -((-cost * 10**9) // 1))
    assert 0 <= cost < (Fraction(1, 2) if odd else Fraction(8190, 4096))
    print("Passed.")


if __name__ == "__main__":
    run(sys.argv[1])
