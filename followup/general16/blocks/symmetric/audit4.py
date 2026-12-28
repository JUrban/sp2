"""Independent four-equal-block check via explicit alternating test tensors."""

import sys, json, lzma
from pathlib import Path
from itertools import product, permutations, combinations_with_replacement, combinations
from functools import lru_cache, reduce
from collections import Counter
from math import factorial, prod, comb
from fractions import Fraction
import numpy as np
from flint import fmpz_mat

root = Path(__file__).parent
sys.path.insert(0, str(root.parent / "last"))
from cross import one, pairmat

if not __debug__:
    raise RuntimeError("Assertions required")


def compositions(n, d):
    for seq in combinations(range(n + d - 1), d - 1):
        a = (-1,) + seq + (n + d - 1,)
        yield tuple(j - i - 1 for i, j in zip(a, a[1:]))


@lru_cache(None)
def expand(d, r):
    # For each tableau form the full row tensor, then alternate all columns.
    A = []
    for shape in reversed(list(compositions(r, d))):
        if tuple(sorted(shape, reverse=True)) != shape:
            continue
        row = [j for j, x in enumerate(shape) for _ in range(x)]
        col = [i for x in shape for i in range(x)]
        ps = list(permutations(range(r)))
        rev = [p for p in ps if all(row[i] == row[p[i]] for i in range(r))]
        anti = [
            (p, (-1) ** sum(p[i] > p[j] for i, j in combinations(range(r), 2)))
            for p in ps
            if all(col[i] == col[p[i]] for i in range(r))
        ]
        test = []
        for a in product(range(d), repeat=r):
            if any(
                row[i] == row[j] and a[i] > a[j] or col[i] == col[j] and a[i] >= a[j]
                for i, j in combinations(range(r), 2)
            ):
                continue
            u = np.zeros((d,) * r, np.int64)
            for p in rev:
                u[tuple(a[t] for t in p)] = 1
            v = sum(sign * u.transpose(p) for p, sign in anti)
            test.append(v.ravel())
        A.append((np.stack(test), len(anti)))
    return A


@lru_cache(None)
def hist(D):
    A = np.array(list(combinations_with_replacement(range(D), 4)), int)
    index = np.zeros((D,) * 4, np.int32)
    for p in permutations(range(4)):
        index[tuple(A[:, p].T)] = np.arange(len(A))
    return A, index


def rawforms(dims, tests):
    shifts = np.cumsum([0] + [z * z for z in dims])
    A, index = hist(int(shifts[-1]))
    out = np.zeros((len(A), 2), object)
    tests = iter(tests)
    for ns in compositions(4, len(dims)):
        sizes = tuple(d for d, n in zip(dims, ns) for j in range(n))
        loc = []
        for k, r in enumerate(ns):
            loc.extend([shifts[k] + np.arange(dims[k] ** 2)] * r)
        idx = index[np.ix_(*loc)].ravel()
        blocks = [expand(d, r) for d, r in zip(dims, ns) if r]
        for group in product(*blocks):
            H = reduce(np.kron, [u for u, d in group])
            # Both copies are alternated, introducing a further column-group factor.
            den = prod(d for u, d in group)
            assert 24 % den == 0
            lift = fmpz_mat(H.tolist())
            for j, F in enumerate(next(tests)):
                if not F:
                    continue
                assert all(len(v) == H.shape[0] and all(type(z) == int for z in v) for v in F)
                M = fmpz_mat(F) * lift
                G = M.transpose() * M * (24 // den)
                C = np.frompyfunc(int, 1, 1)(np.array(G.tolist(), object))
                r = C.reshape(sizes * 2).transpose(0, 4, 1, 5, 2, 6, 3, 7).ravel()
                np.add.at(out[:, j], idx, r)
    assert next(tests, None) is None
    assert np.all(out % 24 == 0)
    return out // 24


def sub(K, U):
    A, index = hist(len(K))
    a, b = np.nonzero(K.T)
    lens = np.bincount(a)
    cut = np.cumsum(lens) - lens
    v = K[b, a]
    H = np.zeros_like(U)
    for lo in range(0, len(A), 25000):
        ids = np.arange(lo, min(lo + 25000, len(A)))
        coef = np.ones(len(ids), int)
        address = np.zeros(len(ids), int)
        for t in range(4):
            j = A[ids, t]
            reps = lens[j]
            i = np.repeat(np.arange(len(j)), reps)
            r = np.arange(len(i)) - np.repeat(np.cumsum(reps) - reps, reps) + cut[j[i]]
            address = address[i] * len(K) + b[r]
            coef = coef[i] * v[r].astype(int)
            ids = ids[i]
        np.add.at(H, index.ravel()[address], coef[:, None] * U[ids])
    return H


def multi(t):
    return 24 // prod(factorial(i) for i in Counter(t).values())


def odd(t):
    return sum(i % 2 for i in t) % 2


def cost(t):
    return sum(i if i < 5 else 1 for i in t)


def verify():
    with lzma.open(root / "witness.json.xz", "rt") as f:
        data = json.load(f)
    h = data["odd"]
    F = data["fourier"]
    L = data["phi"]
    assert (
        len(F) == len(L) == 126
        and all(type(z) == int for z in F + L + [h])
        and min(F) >= 0
        and h > 0
    )
    S, dims, _, K = one(4)
    A, index = hist(len(S))
    U = rawforms(dims, data["tests"])
    print("full tensors assembled", flush=True)
    H = sub(K, U)
    print("orbit coefficients", len(H), flush=True)
    pairs = list(combinations_with_replacement(range(6), 4))
    m = [multi(t) * prod(comb(4, s) if s <= 4 else 16 for s in t) for t in pairs]
    Q = {r: i for i, r in enumerate(pairs)}
    M = {t: i for i, (t, w) in enumerate(S)}
    P = np.array([[M[tuple(r[i] for i in p)] for r, w in S] for p in permutations(range(3))])
    S3 = np.stack([index[tuple(a[A].T)] for a in P])
    val = [0] * 126
    left = Counter()
    mass = Counter()
    buckets = S3.max(0)
    for w, (u, v), cell in zip(A, H, buckets, strict=True):
        d = [Q[tuple(sorted(t))] for t in zip(*(S[i][0] for i in w))]
        val[d[-1]] += v
        if not min(d):
            val[max(d)] += u - v
        elif all(cost(pairs[i]) >= 4 for i in d):
            z = multi(w) * prod(S[i][1] for i in w)
            left[cell] += u - v - L[d[-1]] * z
            mass[cell] += z
    correction = max(Fraction(u, mass[k]) for k, u in left.items())
    print("exact correction", correction, "groups", len(left), flush=True)
    cl = pairmat(4)
    Y = np.zeros((6,) * 4, object)
    for t, z in zip(pairs, F):
        for p in permutations(t):
            Y[p] += z
    for _ in range(4):
        Y = np.tensordot(Y, cl, axes=(0, 0))
    slope = max(
        Fraction(val[i], m[i]) + 4094 * (L[i] + correction) + Y[t] + h * odd(t)
        for i, t in enumerate(pairs)
        if cost(t) >= 4
    )
    z = (val[0] + Y[(0,) * 4] + 4095 * slope) / h
    print("exact bound on mean odd degree", z)
    assert 0 <= z < Fraction(385, 1000)
    print("Independent three-point check passed.")


if __name__ == "__main__":
    verify()
