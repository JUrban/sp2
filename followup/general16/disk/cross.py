"""Independent exact check using inverse Gram matrices and NetworkX.
Requires Python 3.10+, sympy and networkx.
"""

import sys
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, isqrt

import networkx as nx
import sympy as sp

S = 10**11
L = 29 * S // 10
H = 59 * S // 20
YLO = 15 * S // 8
YHI = 19 * S // 10


def dot(a, b):
    return sum(u * v for u, v in zip(a, b))


def gram(m):
    # Check forbidden subgraphs independently by the inverse Gram test.
    for edges in [
        [(0, 1)] * 2,
        [(0, 1), (1, 2)],
        [(0, 1), (2, 3), (4, 5)],
        [(2 * j, 2 * j + 1) for j in range(m)],
    ]:
        matrix = 2 * (sp.eye(14) + sp.ones(14))
        for i, j in edges:
            matrix[i, j] -= 1
            matrix[j, i] -= 1
        inverse = matrix.inv()
        z = inverse * sp.ones(14, 1)
        assert all(t >= 0 for t in z)
        if len(edges) > m or m == 2 and edges[:2] != [(0, 1), (2, 3)]:
            assert 841 * sum(z) > 400
    assert matrix.is_positive_definite
    return inverse


@lru_cache(None)
def class_bound(tail):
    # Ordered tail symbols. Any number exceeding the dispersion test
    # already contains a subcollection of the first forbidden size.
    def limit(word, bound):
        length = len(word)
        if length == 0:
            return 1
        for k in range(2, bound + 1):
            t, r = divmod(k * sum(word), length)
            if k * k * dot(word, word) - r * (t + 1) ** 2 - (length - r) * t**2 < 8 * comb(k, 2):
                return k - 1
        return bound

    a, b = tail.count(-1), tail.count(0)
    distinct = comb(len(tail), a) * comb(len(tail) - a, b)
    suffix = tail[a + b :]
    return limit(tail, distinct * limit(suffix, comb(len(suffix), suffix.count(1))))


def inventory(m):
    inv = gram(m)
    D = 6 * (15 + 2 * m)
    Z = D * inv
    assert all(v.is_integer for v in Z)
    Z = [list(map(int, row)) for row in Z.tolist()]
    u = [sum(row) for row in Z]
    k = sum(u)
    V = 4 * D * S * S - k * L * L
    var = ceildiv((14 + 2 * m) * (H - L) ** 2, 8)
    T = isqrt(4 * D * S * S // k) + 1
    rep = {}
    count = {}
    for tail in combinations_with_replacement(range(-1, 3), 14 - 2 * m):
        for pairs in product(range(-1, 3), repeat=2 * m):
            a = pairs + tail
            va = [dot(z, a) for z in Z]
            proj = dot(a, va)
            residual = 4 * D - proj
            if residual < 0:
                continue
            axis = dot(a, u)
            centered = proj * k - axis * axis
            assert centered >= 0
            slack = max(0, YLO * D - max(L * axis, T * axis), min(L * axis, T * axis) - YHI * D)
            if slack**2 * k > (residual * k + centered) * V:
                continue
            if slack > isqrt(residual * V) + isqrt((var * centered * D) // k) + 2:
                continue
            assert residual > 0 and axis > 0
            key = (residual, axis, tuple(e % (D // 2) for e in va))
            rep[key] = a
            count[key] = count.get(key, 0) + class_bound(tail)
    keys = sorted(rep)
    # Scaled planar product is congruent to minus a^T (D G^{-1}) b.
    rel = [[(-dot(i[2], rep[j])) % (D // 2) for j in keys] for i in keys]
    assert all(rel[i][j] == rel[j][i] for i, j in combinations(range(len(keys)), 2))
    return [(v[0], v[1], max(2, count[v])) for v in keys], rel, k, D


def ceildiv(p, q):
    return (p + q - 1) // q


@lru_cache(None)
def split(t):
    if not t:
        return (0, 0)
    z = t
    for i in range(2, isqrt(t) + 1):
        while z % (i * i) == 0:
            z //= i * i
    v = isqrt(t // z)
    assert v * v * z == t
    return z, v


def root_graph(i, items, rel, D):
    r = items[i][0]
    V = []
    for j in range(i, len(items)):
        target = r * items[j][0]
        for x in range(-isqrt(target), isqrt(target) + 1):
            if x % (D // 2) != rel[i][j]:
                continue
            z, v = split(target - x * x)
            V.append((j, x, v, z))
            if v:
                V.append((j, x, -v, z))
    G = nx.Graph()
    G.add_nodes_from(V)
    # Irrational products require different nontrivial squarefree parts.
    for p, q in combinations(V, 2):
        j, x, u, d = p
        h, y, v, e = q
        if d and e and d != e:
            continue
        if (x * y + u * v * d - r * rel[j][h]) % (r * D // 2) == 0:
            G.add_edge(p, q)
    return G


def certify(m, goal=230):
    items, rel, k, D = inventory(m)
    n = 2 * m + 14
    total = nodes = steps = 0
    worst = 0
    for i, base in enumerate(items):
        G = root_graph(i, items, rel, D)
        nodes += len(G)
        vectors = {}
        # Rotate the anchor by 90 degrees relative to the first implementation.
        for p in G:
            j, x, y, z = p
            den = D * base[0]
            a = isqrt(y * y * z * S * S // den) * (1 if y >= 0 else -1)
            b = isqrt(x * x * S * S // den) * (1 if x >= 0 else -1)
            rho, axis, cap = items[j]
            num = (4 * D - rho) * k - axis * axis
            vectors[p] = axis, a, b, num, cap
        blocks = []
        for C in nx.find_cliques(G):
            total += 1
            if sum(items[p[0]][2] for p in C) > goal:
                blocks.append(C)
        if not blocks:
            continue
        stack = [(0, S // 3, 0, S // 3, blocks)]
        assert (S // 3) ** 2 * D > 4 * D * S * S - k * L * L
        while stack:
            x, a, y, b, blocks = stack.pop()
            steps += 1
            zmin = max(0, abs(x) - a) ** 2 + max(0, abs(y) - b) ** 2
            zmax = (abs(x) + a) ** 2 + (abs(y) + b) ** 2
            surplus = (4 * S * S - zmin) * D - k * L**2
            if surplus < 0:
                continue
            # sigma <= n(H-L)(mean-L)/2; independently
            # sigma <= surplus/D-2(k/D)L(mean-L). Eliminate the mean.
            slope = n * (H - L)
            V = min(ceildiv(n * (H - L) ** 2, 8), ceildiv(slope * surplus, D * slope + 4 * k * L))
            t0 = max(L, isqrt((4 * S * S - zmax - V) * D // k))
            t1 = min(H, isqrt((4 * S * S - zmin) * D // k) + 1)
            if t0 > t1:
                continue

            def price(p):
                axis, u, v, rs, cap = vectors[p]
                mid = x * u + y * v
                width = a * abs(u) + b * abs(v) + 2 * S
                above = (mid - width) // S + axis * t0 // D - YHI
                below = YLO - ceildiv(mid + width, S) - ceildiv(axis * t1, D)
                gap = max(0, above, below)
                if gap == 0:
                    return cap
                if V * rs < gap**2 * D * k:
                    return 0
                # Check the distance variance test by comparing its numerator.
                excess = 2 * D * k * V - rs * V + gap**2 * D * k
                if excess <= 0:
                    return cap
                return min(cap, max(2, (2 * D * k * V) // excess))

            cache = {}
            keep = []
            for C in blocks:
                for p in C:
                    if p not in cache:
                        cache[p] = price(p)
                score = sum(cache[p] for p in C)
                if score > goal:
                    keep.append(C)
                else:
                    worst = max(worst, score)
            if keep:
                assert a + b > 100, (m, goal, x, y, a, b, keep[0])
                if a >= b:
                    h = (a + 1) // 2
                    for sign in (-1, 1):
                        stack.append((x + sign * h, h, y, b, keep))
                else:
                    h = (b + 1) // 2
                    for sign in (-1, 1):
                        stack.append((x, a, y + sign * h, h, keep))
    print(
        "PASS",
        m,
        "target",
        goal,
        "types",
        len(items),
        "nodes",
        nodes,
        "cliques",
        total,
        "boxes",
        steps,
        "largest accepted",
        worst,
        flush=True,
    )


if __name__ == "__main__":
    assert __debug__
    for m in map(int, sys.argv[1:2]) if len(sys.argv) > 1 else range(3):
        certify(m)
