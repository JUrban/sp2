"""Verify mixed four-block three-point bounds by integer contractions."""

from itertools import combinations, combinations_with_replacement, product, permutations
from collections import Counter
from math import comb, prod
from pathlib import Path
import lzma, json, sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "last"))
from verify import block, gram, ceildiv
from parity import char

if not __debug__:
    raise RuntimeError("Assertions required")
P = list(permutations(range(3)))


def tensor(A, B, m):
    a, X = A
    b, Y = B
    out = []
    for i, j, u, v in product(range(a), range(b), range(a), range(b)):
        out.append([(t * m + s, x * y) for t, x in X[i * a + u] for s, y in Y[j * b + v]])
    return a * b, out


def power(k, n):
    raw, w, T = block(k)
    pairs = list(combinations_with_replacement(range(k + 2), n))
    ids = {v: i for i, v in enumerate(pairs)}
    triangles = list(combinations_with_replacement(range(len(raw)), n))
    inv = {t: i for i, t in enumerate(triangles)}
    edges = {tuple(r): i for i, r in enumerate(raw)}
    actions = [[edges[tuple(r[j] for j in p)] for r in raw] for p in P]
    meta = []
    for t in triangles:
        labels = tuple(ids[tuple(sorted(v))] for v in zip(*(raw[j] for j in t)))
        weight = prod(w[j] for j in t) * (1 if t[0] == t[-1] else 2)
        alt = tuple(inv[tuple(sorted(a[j] for j in t))] for a in actions)
        meta.append((*labels, weight, alt))
    if n == 1:
        return pairs, meta, T
    assert n == 2
    mats = []
    for a in reversed(range(len(T))):
        for b in reversed(range(a, len(T))):
            d, X = T[a]
            e, Y = T[b]
            for typ in ["ordinary"] if a < b else ["symmetric", "exterior"]:
                if typ == "ordinary":
                    rows = list(product(range(d), range(e)))
                if typ == "symmetric":
                    rows = list(combinations_with_replacement(range(d), 2))
                if typ == "exterior":
                    rows = list(combinations(range(d), 2))
                if not rows:
                    continue
                terms = []
                for (i, j), (u, v) in product(rows, repeat=2):
                    left = [(i, j)]
                    right = [(u, v, 1)]
                    if typ == "symmetric":
                        if i != j:
                            left.append((j, i))
                        if u != v:
                            right.append((v, u, 1))
                    if typ == "exterior":
                        right.append((v, u, -1))
                    val = Counter()
                    for (g, h), (s, t, sign) in product(left, right):
                        for l, x in X[g * d + s]:
                            for r, y in Y[h * e + t]:
                                val[inv[tuple(sorted((l, r)))]] += sign * x * y
                    terms.append([(m, z) for m, z in val.items() if z])
                mats.append((len(rows), terms))
    return pairs, meta, mats


def merge(parts):
    pairs, meta, mats = power(*parts[0])
    for unit in parts[1:]:
        q, h, W = power(*unit)
        pairs = [a + b for a in pairs for b in q]
        x = len(q)
        r = len(h)
        meta = [
            (a * x + d, b * x + e, c * x + f, g * j, tuple(i * r + t for i, t in zip(u, v)))
            for a, b, c, g, u in meta
            for d, e, f, j, v in h
        ]
        mats = [tensor(X, Y, r) for X in mats for Y in W]
    return pairs, meta, mats


def expand(A, B, tests):
    k = len(B[1])
    U = [0] * (len(A[1]) * k)
    V = U.copy()
    assert len(A[2]) * len(B[2]) == len(tests)
    print("matrix pairs", len(tests), "local types", len(U), flush=True)
    for ((a, X), (b, Y)), (F, G) in zip(product(A[2], B[2]), tests):
        if not F and not G:
            continue
        L = gram(F, a * b)
        R = gram(G, a * b)
        for i, j, t, h in product(range(a), range(b), range(a), range(b)):
            s = i * b + j
            r = t * b + h
            v = R[s][r]
            u = L[s][r] - v
            if u or v:
                W = Y[j * b + h]
                for x, c in X[i * a + t]:
                    row = x * k
                    cu = c * u
                    cv = c * v
                    for y, d in W:
                        U[row + y] += cu * d
                        V[row + y] += cv * d
    print("Gram contractions finished", flush=True)
    return U, V


def verify(fn):
    with lzma.open(fn, "rt") as f:
        data = json.load(f)
    blocks = data["blocks"]
    assert len(blocks) == 4 and sum(blocks) == 16 and sorted(blocks) == blocks
    assert all(type(k) == int and k > 0 for k in blocks)
    odd = blocks == [2, 2, 6, 6]
    print("blocks", blocks, "charge", "not even" if odd else "nonintegral")
    parts = list(Counter(blocks).items())
    mid = len(parts) // 2
    A = merge(parts[:mid])
    B = merge(parts[mid:])
    U, V = expand(A, B, data["tests"])
    pairs = [p + q for p in A[0] for q in B[0]]

    def mult(p):
        return 2 ** (
            sum(n == 2 for n in Counter(blocks).values())
            - sum(n == 2 for n in Counter(zip(blocks, p)).values())
        )

    mass = [
        mult(p) * prod(comb(k, x) if x <= k else 1 << k for k, x in zip(blocks, p)) for p in pairs
    ]
    assert sum(mass) == 2**20
    costs = [sum(4 * x if x <= k else k for k, x in zip(blocks, p)) for p in pairs]
    legal = [v >= 16 for v in costs]
    h = data["coefficient"]
    L = data["phi"]
    Y = data["fourier"]
    assert len(L) == len(Y) == len(pairs)
    assert all(type(x) == int for x in L + Y + [h]) and min(Y) >= 0 and h > 0
    D = [0] * len(pairs)
    delta = None
    nt = 0
    n = len(B[0])
    r = len(B[1])
    p = 0
    for a, b, c, g, act in A[1]:
        R = [j * r for j in act]
        for d, e, f, j, src in B[1]:
            s = a * n + d
            t = b * n + e
            u = c * n + f
            D[u] += V[p]
            if not (s and t and u):
                D[max(s, t, u)] += U[p]
            elif legal[s] and legal[t] and legal[u]:
                rel = [x + y for x, y in zip(R, src)]
                if min(rel) == p:
                    nt += 1
                    w = g * j
                    z = ceildiv(sum(U[x] for x in rel) - 2 * w * (L[s] + L[t] + L[u]), 6 * w)
                    if delta is None or z > delta:
                        delta = z
            p += 1
    assert p == len(U)
    print("valid triple orbits", nt, "correction", delta, flush=True)
    perms = [p for p in permutations(range(4)) if [blocks[i] for i in p] == blocks]

    def pair(q):
        return sum(
            y * sum(prod(char(k, v[i], x) for k, i, x in zip(blocks, p, q)) for p in perms)
            for v, y in zip(pairs, Y)
            if y
        )

    b = max(
        ceildiv(D[i], mass[i])
        + 4094 * (L[i] + delta)
        + pair(p)
        + h * (costs[i] % (8 if odd else 4) != 0)
        for i, p in enumerate(pairs)
        if legal[i]
    )
    z = D[0] + pair(pairs[0])
    G = z + 4095 * b
    print("constant", z, "slope", b)
    print("multiplier", h, "numerator", G)
    print("mean bad degree at most", ceildiv(G * 10**9, h), "/ 10^9")
    assert G >= 0
    if odd:
        assert 2 * G < h
    else:
        assert 4096 * G < 8190 * h
    print("Passed.")


if __name__ == "__main__":
    verify(sys.argv[1])
