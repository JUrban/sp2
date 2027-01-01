"""Unbalanced four-direction windows and local patch comparisons."""

from collections import Counter
from itertools import product, combinations, permutations
from functools import lru_cache


def dot(i, j):
    return -1 if (i & j).bit_count() % 2 == 0 else 1


def rectangles():
    R = {}
    pairs = list(combinations(range(16), 2))
    for a, b in product(pairs, repeat=2):
        data = tuple(dot(i, j) for i in a for j in b)
        if sum(u == 1 for u in data) % 2 != 1:
            continue
        key = (a[0] == 0, b[0] == 0, data)
        R.setdefault(key, (a, b))
    return list(R.values())


def height_base(end, t):
    return ([0, 3, 3, 6] if end == 3 else [0, 4, -1, 3])[t]


def vector_height(end, a, b):
    if end == 3:
        return tuple(3 if i == 0 else -1 for i in a + b)
    return tuple(4 if i == 0 else 0 for i in a) + (-1,) * len(b)


def forms(end):
    for flip in range(2):
        for swap in range(2 if end == 3 else 1):
            yield (-1 if flip else 1), swap, (end if flip else 0)


def sw(s, a):
    return (a & 1) * 2 + (a >> 1) if s else a


@lru_cache(None)
def label(end, phase):
    return min(sw(s, phase) ^ t for _, s, t in forms(end))


@lru_cache(None)
def pair(end, p, q, a, b, X, Y):
    # Signed difference written in the two frames, with unused directions dropped.
    A = [(i, x) for i, x in zip(a, X) if x]
    B = [(j, y) for j, y in zip(b, Y) if y]
    keys = []
    for f, s, t in forms(end):
        for T, Z in ((f, (p, q)), (-f, (q, p))):
            i, j = (sw(s, z) ^ t for z in Z)
            for R, S in product(permutations(A), permutations(B)):
                r, l = (S, R) if s else (R, S)
                keys.append(
                    (
                        i,
                        j,
                        tuple((t == 0, x * T) for t, x in r),
                        tuple((t == 0, x * T) for t, x in l),
                        tuple(dot(t, u) for t, _ in r for u, _ in l),
                    )
                )
    return min(keys)


def size(a, b, z):
    return 4 * sum(x * x for x in z) + 2 * sum(
        x * y * dot(i, j) for x, i in zip(z, a) for y, j in zip(z[len(a) :], b)
    )


def build(a, b, t, V, end):
    n = len(V)
    r = len(a)
    nodal = vector_height(end, a, b)
    colors = [t ^ (sum(z[:r]) & 1) ^ (2 * (sum(z[r:]) & 1)) for z in V]
    P = [
        sum(x * y for x, y in zip(z, nodal)) + height_base(end, t) - height_base(end, c)
        for z, c in zip(V, colors)
    ]
    key = []
    Q = [0] * n
    for i, c in enumerate(colors):
        e = 1 if c == end else -1 if c == 0 else 0
        key.append(((i,), (label(end, c),), 2 * e * P[i]))
        for j in range(i + 1, n):
            d = colors[j]
            z = tuple(v - u for u, v in zip(V[i], V[j]))
            if size(a, b, z) < 8:
                continue
            Q[i] |= 1 << j
            key.append(
                ((i, j), pair(end, c, d, a, b, z[:r], z[r:]), e * (P[i] + P[j]) if d == c else 0)
            )

    def enum(bitset, allowed):
        yield bitset
        while allowed:
            k = allowed & -allowed
            allowed -= k
            yield from enum(bitset + k, allowed & Q[k.bit_length() - 1])

    patterns = list(enum(0, (1 << n) - 1))
    free = {sum(1 << j for j, c in enumerate(colors) if c == q) for q in (0, end)}
    return [(sum(1 << j for j in z), k, d) for z, k, d in key], patterns, free


def boxes(end, all_types=False):
    for a, b in rectangles():
        if not all_types and set(a + b) != {0, 1}:
            continue
        for t in range(4):
            yield a, b, t, list(product((0, 1), repeat=4))


def columns(end, source):
    keys = {}
    rows = []
    blocks = []
    labels = Counter((label(end, p),) for p in range(4))
    for a, b, t, W in source:
        K, R, E = build(a, b, t, W, end)
        data = []
        for mask, key, delta in K:
            column = keys.setdefault(key, len(keys))
            data.append((column, delta, mask))
        blocks.append((a, b, t, data, R, E))
    objective = [0] * len(keys)
    for k, j in keys.items():
        objective[j] = -labels[k]
    return blocks, objective


def matrix(end, blocks, objective):
    import numpy as np
    from scipy.sparse import coo_matrix

    # Integrated probability deviations. Each free scalar is unconstrained.
    cost = list(objective)
    bounds = [(None, None)] * len(cost)
    A = []
    B = []
    C = []
    rhs = []
    for a, b, t, K, R, E in blocks:
        idx = len(cost)
        for mask in R:
            bounds.append((None if mask in E else 0, None))
            cost.append(0)
        for col, delta, probe in [(-1, 0, 0)] + K:
            row = len(rhs)
            rhs.append(delta)
            for j, P in enumerate(R):
                if (P & probe) == probe:
                    A.append(row)
                    B.append(idx + j)
                    C.append(1)
            if col != -1:
                A.append(row)
                B.append(col)
                C.append(-1)
    mat = coo_matrix((C, (A, B)), shape=(len(rhs), len(cost))).tocsr()
    return np.array(cost), mat, np.array(rhs), bounds


def test(end, source):
    from scipy.optimize import linprog

    blocks, ob = columns(end, source)
    c, A, b, bounds = matrix(end, blocks, ob)
    print(
        "blocks", len(blocks), "shape", A.shape, "probabilities", len(ob), "nnz", A.nnz, flush=True
    )
    res = linprog(c, A_eq=A, b_eq=b, bounds=bounds, options={"time_limit": 30})
    print(res.message, res.fun, flush=True)
    if res.success:
        z = res.eqlin.marginals
        print(
            "cost", height_base(end, end) + res.fun / 2, "nonzero", sum(abs(z) > 1.0e-6), flush=True
        )
    return res, blocks, ob


if __name__ == "__main__":
    for end in (3, 1):
        for wide in (False, True):
            test(end, boxes(end, wide))
