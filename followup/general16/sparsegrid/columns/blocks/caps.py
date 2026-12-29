"""Projection count in fifteen dimensions when an inner product is odd.

Uses exact integer calculations. A greedy choice of caps is followed by
a separate test of the chosen cap on every point it removes. No input data.
"""

import math
from itertools import permutations, product
from functools import lru_cache

import numpy as np


def require(q):
    if not q:
        raise ArithmeticError("failed integer test")


def vectors(k, lo, hi):
    return np.array(list(product(range(lo, hi + 1), repeat=k)), dtype=np.int64)


def canonical(g):
    degrees = g.sum(0)
    perm = degrees.argsort()
    u = g[perm][:, perm]
    sizes = np.unique(degrees, return_counts=True)[1]
    starts = sizes.cumsum() - sizes
    choices = [permutations(range(t, t + i)) for t, i in zip(starts, sizes)]
    return min(
        u[list(p)][:, list(p)].tobytes() for seq in product(*choices) for p in (sum(seq, ()),)
    )


def inverse(g):
    # For successive leading principal submatrices store the determinant
    # and adjugate. This is only called on positive definite blocks.
    d = 4
    a = np.ones((1, 1), dtype=np.int64)
    for k in range(1, len(g)):
        v = g[:k, k]
        u = a @ v
        b = int(4 * d - u @ v)
        require(b > 0)
        c = b * a + np.outer(u, u)
        require(not (c % d).any())
        a = np.block([[c // d, -u[:, None]], [-u[None, :], np.array([[d]], dtype=np.int64)]])
        d = b
    require(np.array_equal(a @ g, d * np.eye(len(g), dtype=np.int64)))
    return d, a


def components():
    unit = np.array([[4]], dtype=np.int64)
    out = [(1, unit, 1)]
    prev = [unit]
    for k in range(1, 7):
        seen = set()
        nxt = []
        a = vectors(k, 0, 2)[1:]
        for g in prev:
            d, t = inverse(g)
            margins = 4 * d - ((a @ t) * a).sum(1)
            use = margins >= 0 if k < 6 else margins == 0
            for j in np.flatnonzero(use):
                m = 4 * np.eye(k + 1, dtype=np.int64)
                m[:k, :k] = g
                m[k, :k] = m[:k, k] = -a[j]
                key = canonical(m)
                if key in seen:
                    continue
                seen.add(key)
                r = k + int(margins[j] > 0)
                c = 2 * r - k - 1
                if r > k:
                    nxt.append(m)
                if c <= 5:
                    out.append((c, m, r))
        print("size", k + 1, "distinct", len(seen), "positive definite", len(nxt))
        prev = nxt
    return out


def join(cs, remaining):
    if remaining == 0:
        yield ()
    for i, (c, g, r) in enumerate(cs):
        if c <= remaining:
            for tail in join(cs[i:], remaining - c):
                yield ((g, r),) + tail


@lru_cache(None)
def evaluations(r):
    return vectors(r, -3, 1)


def projections(data, missing, h):
    D = math.prod(t[2] for t in data)
    if not missing and math.isqrt(D) ** 2 != D:
        return None
    require(D <= 2**20)
    # L is D times the squared projection onto all components
    # processed so far, excluding the antipodal pairs.
    L = np.array([0], dtype=np.int64)
    U = np.zeros((1, 0), dtype=np.int64)
    gram = np.zeros((0, 0), dtype=np.int64)
    for g, r, d, a in data:
        v = evaluations(r)
        p = v @ a
        z = p @ g[:r]
        w = (p * v).sum(1)
        use = (z.min(1) >= -3 * d) & (z.max(1) <= d) & (z[:, -1] % d == 0) & (w <= 6 * d)
        i, j = np.where(L[:, None] + (D // d) * w[None, use] <= 6 * D)
        U = np.column_stack([U[i], v[use][j]])
        L = L[i] + (D // d) * w[use][j]
        gram = np.pad(gram, ((0, r), (0, r)))
        gram[-r:, -r:] = a * (D // d)
    index, k = np.where(4 * L[:, None] + np.arange(h + 1)[None, :] * D <= 24 * D)
    R = (24 - k) * D - 4 * L[index]
    if missing:
        f = np.array([math.isqrt(int(x)) for x in R], dtype=np.int64)
        take = f * f == R
    else:
        f = np.zeros_like(R)
        take = R == 0
    S = U[index[take]]
    f = f[take]
    V = 24 - k[take]
    more = f > 0
    S = np.vstack([S, S[more]])
    V = np.r_[V, V[more]]
    f = np.r_[f, -f[more]]
    A = 4 * (S @ gram) @ S.T + np.outer(f, f)
    require(np.array_equal(A.diagonal(), V * D))
    require((V > 8).all() and (abs(A) <= 24 * D).all())
    return A, 4 * D


def cover(A, s, cap, extra):
    rem = np.arange(len(A))
    total = 0
    while len(rem):
        C = A[rem][:, rem]
        # Choose a direction from a pattern or a sum of two patterns.
        if extra and len(rem) < 160:
            i, j = np.where(np.triu(C >= 0))
        else:
            i = j = np.arange(len(rem))
        T = C[i] + C[j]
        norms = C.diagonal()[i] + C.diagonal()[j] + 2 * C[i, j]
        require((norms > 0).all())
        v = norms[:, None] * s
        b = np.maximum(T, 0) ** 2 - 2 * v
        cost = np.minimum(17, 4 * v // np.maximum(b, 1))
        require((cost >= 1).all())
        gain = np.zeros((len(i), 18), dtype=np.int64)
        np.add.at(gain, (np.arange(len(i))[:, None], cost), cap[rem])
        gain = gain.cumsum(1)[:, 1:17]
        # The ranking is immaterial. A common multiple avoids ties
        # depending on the machine.
        score = gain * (720720 // np.arange(1, 17))
        row, c = np.unravel_index(score.argmax(), score.shape)
        price = int(c) + 1
        take = cost[row] <= price
        require(take.any())
        # Exact check on each covered pattern. x is its product with
        # the chosen direction, n is that direction's squared norm.
        a = rem[i[row]]
        b = rem[j[row]]
        n = int(A[a, a] + 2 * A[a, b] + A[b, b])
        require(n > 0)
        x = A[a, rem[take]] + A[b, rem[take]]
        require((x > 0).all())
        require(((price + 1) * x * x > (2 * (price + 1) + 4) * n * s).all())
        total += price
        rem = rem[~take]
    return total


def test(cs, c, missing):
    count = checked = largest = 0
    for parts in join(cs, c - 2 * missing):
        if not any((g == -1).any() for g, r in parts):
            continue
        h = 15 - sum(r for g, r in parts) - missing
        require(h >= 0)
        data = [(g, r, *inverse(g[:r, :r])) for g, r in parts]
        result = projections(data, missing, h)
        if result is None:
            continue
        A, s = result
        count += 1
        checked += len(A)
        # One cap per pattern is often sufficient.
        cap = 4 * s // (A.diagonal() - 2 * s)
        total = int(cap.sum())
        for extra in (False, True):
            if total > 16 * c:
                total = cover(A, s, cap, extra)
        largest = max(largest, total)
        require(total <= 16 * c)
    print(
        "deficit",
        c,
        "missing",
        missing,
        "types",
        count,
        "patterns",
        checked,
        "largest bound",
        largest,
    )


if __name__ == "__main__":
    cs = components()
    for c in range(2, 6):
        for missing in range((c - 2) // 2 + 1):
            test(cs, c, missing)
    print("PASS")
