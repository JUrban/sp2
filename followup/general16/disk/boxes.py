"""Verify simultaneous cap bounds with integer arithmetic, Python 3.10+.

No floating-point filters. At every search node a rational inequality suffices.
All coordinates of the planar projection of -v use scale S.
"""

from functools import lru_cache
from itertools import product
from math import comb, isqrt
from collections import defaultdict, Counter
import sys

K = 14
S = 10**8
L, U = 29 * S // 10, 59 * S // 20
A, B = 15 * S // 8, 19 * S // 10


def ceildiv(x, y):
    return -((-x) // y)


def word_cap(d, w):
    """First infeasible subcode of d-bit words of weight w with distance >=8."""
    for size in range(2, 1000):
        m, r = divmod(size * w, d) if d else (0, 0)
        pairs = d * m * (size - m) + r * (size - 2 * m - 1)
        if pairs < 4 * size * (size - 1):
            return size - 1
    raise AssertionError


def ceiling_root(p, q):
    # one outward unit even if exact
    return isqrt(p // q) + 1


def all_types(m):
    n = K + 2 * m
    D = 6 * (n + 1)
    d = K - 2 * m
    T = ceiling_root(8 * (n + 1) * S * S, n)
    V = 4 * S * S - (L * L * n // (2 * (n + 1)))
    W = ceildiv(n * (U - L) ** 2, 8)
    counts = defaultdict(int)
    # First 2m coordinates are the exceptional pairs.
    for v in product(range(-1, 3), repeat=2 * m):
        pairs = list(zip(v[::2], v[1::2]))
        residues = tuple((a - b) % 3 for a, b in pairs)
        for neg in range(d + 1):
            for zeros in range(d - neg + 1):
                for ones in range(d - neg - zeros + 1):
                    twos = d - neg - zeros - ones
                    s = -neg + ones + 2 * twos + 2 * sum(v)
                    j = 3 * (neg + ones + 4 * twos) + 4 * sum(
                        a * a + a * b + b * b for a, b in pairs
                    )
                    q = (24 - j) * (n + 1) + 3 * s * s
                    r = (4 * D - q) * n - 3 * s * s
                    if q < 0 or r < 0:
                        continue
                    err1 = ceiling_root((q * n + r) * V, D * n)
                    err2 = ceiling_root(q * V, D) + ceiling_root(W * r, D * n)
                    err = min(err1, err2)
                    left, right = sorted((s * L, s * T))
                    if right < (A - err) * 2 * (n + 1) or left > (B + err) * 2 * (n + 1):
                        continue
                    assert q > 0 and s > 0
                    weight = comb(d, neg) * comb(d - neg, zeros) * word_cap(d - neg - zeros, ones)
                    total = -neg + ones + 2 * twos
                    norm = neg + ones + 4 * twos
                    for size in range(2, weight + 1):
                        mean, rem = divmod(size * total, d)
                        if size * size * norm - d * mean**2 - rem * (2 * mean + 1) < 4 * size * (
                            size - 1
                        ):
                            weight = size - 1
                            break
                    counts[(s, residues, q)] += weight
    return {t: max(2, counts[t]) for t in sorted(counts, key=lambda t: (-counts[t], t))}


def residue(c, d, D):
    s, i, _ = c
    t, j, _ = d
    return (3 * s * t + D // 3 * sum(a * b for a, b in zip(i, j))) % (D // 2)


def grid(colors, D):
    # Orient the first present class along the positive x-axis.
    c = colors[0]
    q = c[2]
    for d in colors:
        bound = isqrt(q * d[2])
        start = -bound + (residue(c, d, D) + bound) % (D // 2)
        for j in range(start, bound + 1, D // 2):
            h = q * d[2] - j * j
            yield d, j, h, 1
            if h:
                yield d, j, h, -1


def adjacency(vertices, q, D):
    # adjacency bitmasks, using (jl + signs sqrt(hk))/q for the dot
    # product multiplied by D. Denominators are never rounded.
    adj = [0] * len(vertices)
    for i, (c, j, h, e) in enumerate(vertices):
        for p, (d, l, k, f) in enumerate(vertices[:i]):
            a = isqrt(h * k)
            if a * a != h * k:
                continue
            if (j * l + e * f * a - q * residue(c, d, D)) % (q * (D // 2)):
                continue
            adj[p] |= 1 << i
            adj[i] |= 1 << p
    return adj


def indices(mask):
    while mask:
        u = mask & -mask
        mask ^= u
        yield u.bit_length() - 1


def cliques(adj):
    # Bron-Kerbosch maximal clique enumeration with a pivot.
    def search(used, possible, done):
        if not possible:
            if not done:
                yield used
            return
        pivot = max(indices(possible | done), key=lambda j: (possible & adj[j]).bit_count())
        for j in indices(possible & ~adj[pivot]):
            yield from search(used + (j,), possible & adj[j], done & adj[j])
            possible ^= 1 << j
            done |= 1 << j

    yield from search((), (1 << len(adj)) - 1, 0)


def point(P, q0, D, n, caps):
    c, j, h, e = P
    s, _, q = c
    x = isqrt(S * S * j * j // (D * q0)) * (1 if j >= 0 else -1)
    y = isqrt(S * S * h // (D * q0)) * e
    r = (4 * D - q) * n - 3 * s * s
    assert r >= 0
    return (s, x, y, r, caps[c])


def variance(n, box):
    a, b, c, d = box
    near = max(0, a, -b) ** 2 + max(0, c, -d) ** 2
    far = max(-a, b) ** 2 + max(-c, d) ** 2
    assert near <= far
    denom = 2 * (n + 1)
    V = 4 * S * S - near - L * L * n // denom
    if V < 0:
        return None
    W = ceildiv(n * (U - L) ** 2, 8)
    low = max(L, isqrt((4 * S * S - far - W) * denom // n))
    high = min(U, ceiling_root((4 * S * S - near) * denom, n))
    # Correlate the variance bound with the lower endpoint of the mean.
    residual = (4 * S * S - far) * denom - n * L * L
    slope = n * (high + L) + (n + 1) * n * (U - L)
    low = max(low, L + residual // slope)
    V = 4 * S * S - near - low * low * n // denom
    if V < 0:
        return None
    if high < low:
        return None
    var = min(W, V, ceildiv(n * (high - L) * (U - low), 2))
    return low, high, var


def charge(P, n, D, box, lower, upper, var):
    s, x, y, r, cap = P
    a, b, c, d = box
    # Each coefficient x,y approximates a coordinate to one unit on scale S,
    # and both box coordinates have magnitude <= S/2.
    left = min(a * x, b * x) + min(c * y, d * y)
    right = max(a * x, b * x) + max(c * y, d * y)
    lo = s * lower // (2 * (n + 1)) + left // S - 1
    hi = ceildiv(s * upper, 2 * (n + 1)) + ceildiv(right, S) + 1
    gap = max(0, A - hi, lo - B)
    if not gap:
        return cap
    if var == 0:
        return 0
    # R=rad/den is a squared enclosing radius after translation.
    den = D * n * var
    rad = r * var - gap * gap * D * n
    if rad < 0:
        return 0
    if rad >= 2 * den:
        return cap
    return max(2, min(cap, 2 * den // (2 * den - rad)))


def verify(m, target):
    n = K + 2 * m
    D = 6 * (n + 1)
    caps = all_types(m)
    stats = Counter()
    assert 4 * L * L * n >= 15 * S * S * 2 * (n + 1)  # projection norm squared <=1/4
    stats["types"] = len(caps)
    for start, c in enumerate(caps):
        q0 = c[2]
        V = list(grid(list(caps)[start:], D))
        stats["vertices"] += len(V)
        P = [point(p, q0, D, n, caps) for p in V]
        G = adjacency(V, q0, D)
        active = []
        for C in cliques(G):
            stats["cliques"] += 1
            if sum(P[j][-1] for j in C) > target:
                active.append(C)
        if not active:
            continue

        def search(box, active, depth):
            stats["boxes"] += 1
            stats["depth"] = max(depth, stats["depth"])
            interval = variance(n, box)
            if interval is None:
                return
            C2 = []
            costs = {}
            worst = 0
            for C in active:
                total = 0
                for j in C:
                    if j not in costs:
                        costs[j] = charge(P[j], n, D, box, *interval)
                    total += costs[j]
                if total > target:
                    C2.append(C)
                worst = max(worst, total)
            if not C2:
                stats["worst"] = max(stats["worst"], worst)
                return
            a, b, c, d = box
            if depth == 22:
                raise AssertionError(
                    (m, target, box, interval, worst, [(V[j], costs[j]) for j in C2[0] if costs[j]])
                )
            for l, r in [(a, (a + b) // 2), ((a + b) // 2, b)]:
                for t, u in [(c, (c + d) // 2), ((c + d) // 2, d)]:
                    search((l, r, t, u), C2, depth + 1)

        search((-S // 2, S // 2, -S // 2, S // 2), active, 0)
    print("PASS", m, "missing pairs,", target, "maximum allowed,", dict(stats), flush=True)


if __name__ == "__main__":
    assert __debug__
    for m in map(int, sys.argv[1:2]) if len(sys.argv) > 1 else range(3):
        verify(m, int(sys.argv[2]) if len(sys.argv) > 2 else [230, 208, 230][m])
