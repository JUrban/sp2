"""Midpoint shells and the obstructions from totally singular label planes.

Coordinates of Y are doubled. Norm 4 means 16 in stored coordinates.
"""

import numpy as np
from itertools import product, combinations
from collections import defaultdict, Counter
from functools import reduce
from operator import xor
from math import comb

I = range(16)


def mask(X):
    return sum(1 << int(i) for i in X)


def parity(a, b):
    return int(a & b).bit_count() % 2


def support(t):
    return [i for i in I if t >> i & 1]


hyper = [mask(i for i in I if parity(i, j)) for j in I]
affine = hyper + [v ^ 65535 for v in hyper]
pairs = list(combinations([1, 2, 4, 8], 2))
wedges = [hyper[i] & hyper[j] for i, j in pairs]
quad = [reduce(xor, (wedges[i] for i in range(6) if w >> i & 1), 0) for w in range(64)]
labels = {m ^ f: w for w, m in enumerate(quad) for f in affine}
assert len(labels) == 2048


def q(t):
    return ((t & 1) & ((t >> 1) & 1)) ^ ((quad[t >> 2].bit_count() // 2) % 2)


def orth(x, y):
    return q(x) ^ q(y) ^ q(x ^ y) == 0


singular = [x for x in range(1, 256) if not q(x)]
odd = [x for x in range(1, 256) if q(x)]
planes = [(x, y, x ^ y) for x, y in combinations(singular, 2) if y < (x ^ y) and q(x ^ y) == 0]
assert len(planes) == 1575


def tag(a):
    s = a[0] % 2
    z = [(d - s) // 2 for d in a]
    assert sum(z) % 2 == 0 and all(2 * i + s == j for i, j in zip(z, a))
    return s + 2 * ((sum(z) // 2) % 2) + 4 * labels[mask(i for i in I if z[i] % 2)]


def roots():
    E = np.eye(16, dtype=np.int16)
    for x in E:
        yield 4 * x
        yield -4 * x
    for m in labels:
        if m.bit_count() == 4:
            for signs in product([-2, 2], repeat=4):
                z = np.zeros(16, dtype=np.int16)
                z[support(m)] = signs
                yield z
        yield np.array([1 - 2 * (m >> i & 1) for i in I], dtype=np.int16)


def frames():
    root = defaultdict(list)
    for z in roots():
        root[int(tag(z))].append(z)
    assert sorted(root) == singular
    R = np.array([root[t] for t in singular])
    assert R.shape == (135, 32, 16) and np.all(abs(R @ R.transpose(0, 2, 1)).sum(2) == 32)
    return R


types = [(f, g) for f in range(1, 16) for g in range(1, 16) if parity(f, g)]


def anchor(f, g):
    v = np.array([(hyper[f] >> i) & 1 for i in I], dtype=np.int16)
    v[g] = -1
    v[0] = 2
    assert v.sum() % 4 == 0 and v @ v == 12
    return v


def incidence():
    # Normalizing one site to zero, point ell/2 has a unique neighboring
    # root on each singular label with scalar product two with ell/2.
    R = frames()
    A = np.array([anchor(f, g) for f, g in types])
    X = (A @ R.reshape(-1, 16).T).reshape(120, 135, 32)
    assert np.all((X == 8).sum(-1) == 1)
    D = R[np.arange(135), X.argmax(axis=2)]
    out = D @ D.transpose(0, 2, 1)
    idx = {x: i for i, x in enumerate(singular)}
    bad = np.asarray([out[:, idx[x], idx[y]] == 0 for x, y, t in planes], dtype=bool)
    assert np.all(bad.sum(1) == 24)
    assert np.all(bad.sum(0) == 315)
    return bad


def span(B):
    S = {0}
    for b in B:
        assert b not in S
        S |= {x ^ b for x in S}
    return sorted(S)


def typespace(S):
    rad = [x for x in S if all(orth(x, y) for y in S)]
    return len(S), len(rad), sum(q(x) for x in S), sum(q(x) for x in rad)


def spaces(k, start=(), S=None):
    if S is None:
        S = [0]
    if len(start) == k:
        yield start, sorted(S)
        return
    lo = 1 if not start else 1 << start[-1].bit_length()
    hi = 1 << (9 - k + len(start))
    for b in range(lo, hi):
        if any(b ^ x < b for x in S):
            continue
        yield from spaces(k, (*start, b), S + [b ^ x for x in S])


def reps(k):
    # Take one example for each restricted isometry type
    sig = {1: 2, 2: 4, 3: 5, 4: 7, 5: 4, 6: 4, 7: 2, 8: 1}
    found = set()
    for B, S in spaces(k):
        key = typespace(S)
        if key in found:
            continue
        found.add(key)
        yield key, B, S
        # Some subspaces split in Omega even if they agree in full O.


def dirs(S):
    return [i for i, (x, y, z) in enumerate(planes) if x in S and y in S]


if __name__ == "__main__":
    bad = incidence()
    print("planes", len(planes), "center types", len(types))
    for k in range(1, 9):
        for key, B, S in reps(k):
            d = dirs(set(S))
            vals = Counter(map(int, bad[d, :].sum(0)))
            print(key, B, len(d), sorted(vals.items()), flush=True)
