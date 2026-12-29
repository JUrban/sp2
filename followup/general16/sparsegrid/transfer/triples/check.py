"""Check the directed layer bound with the Python standard library only."""

import lzma
from collections import defaultdict
from itertools import combinations, permutations, product
from pathlib import Path


def check(ok):
    if not ok:
        raise ArithmeticError("invalid layer certificate")


axis = [tuple(s * int(i == j) for i in range(4)) for s in (2, -2) for j in range(4)]
signs = list(product((1, -1), repeat=4))
halves = [[w for w in signs if w.count(-1) % 2 == p] for p in (0, 1)]
forms = [axis, *halves]
zero = (0, 0, 0, 0)


def encode(i, j, a, b):
    return 128 * i + 64 * ((j - i) % 3 - 1) + 8 * a + b


roots = []
types = []
for i in range(3):
    for p in range(2):
        j = (i + 1 + p) % 3
        for a, b in product(range(8), repeat=2):
            check(encode(i, j, a, b) == len(roots))
            row = [zero] * 3
            row[i] = axis[a]
            row[j] = halves[p][b]
            roots.append(sum(row, ()))
            types.append((i, j, a, b))


def dot(v, w):
    return sum(a * b for a, b in zip(v, w))


adj = [set(j for j, v in enumerate(roots) if dot(v, u) <= 0) for u in roots]
grid = [a + b + c for a, b, c in product(axis, repeat=3)]
allowed = [sum(1 << j for j, y in enumerate(grid) if dot(y, u) <= 2) for u in roots]


def allowance(star):
    # Count pairs supported on different pairs of coordinates
    # and contributing -1/2 at the intersection.
    c = 0
    m = [[0] * 3 for _ in range(3)]
    for p in star:
        i, j, _, _ = types[p]
        m[i][j] += 1
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        c += m[j][i] * m[k][i] + m[j][i] * m[i][k] + m[k][i] * m[i][j]
    estimates = []
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        estimates.append(8 * sum(m[i]) + m[j][i] * m[k][i])
    return c, min(estimates)


# Group in a four-dimensional block fixing the tail symbol +e_0.
local = []
for perm in permutations(range(1, 4)):
    for eps in halves[0]:
        if eps[0] != 1:
            continue

        def act(v):
            return tuple(s * v[i] for s, i in zip(eps, (0,) + perm))

        local.append(tuple(tuple(f.index(act(x)) for x in f) for f in forms))
check(len(local) == 24)


def moves(s):
    # Each component can be changed independently. Index 0 for +e_0 is fixed.
    for i in range(3):
        incoming = [r for r in s if types[r][1] == i]
        yield [
            (op, tuple(8 * (r // 8) + op[1 + (r // 64) % 2][r % 8] for r in incoming))
            for op in local
        ]


def seeds():
    # Up to relabeling blocks, a cyclic triangle or a two-cycle with an extra arrow.
    reps = set()
    for targets in ((1, 2, 0), (1, 0, 0)):
        for letters in product(range(8), repeat=3):
            s = tuple(encode(i, targets[i], 0, letters[i]) for i in range(3))
            if all(p in adj[q] for p, q in combinations(s, 2)):
                y = sum((min(im for op, im in options) for options in moves(s)), ())
                reps.add(tuple(sorted(y)))
    return sorted(reps)


def stabilizers(s, pool):
    groups = []
    for i, options in enumerate(moves(s)):
        incoming = tuple(r for r in s if types[r][1] == i)
        groups.append([op for op, im in options if im == incoming])
    for g in product(*groups):

        def act(r):
            i, j, a, b = types[r]
            return encode(i, j, g[i][0][a], g[j][(j - i) % 3][b])

        check(all(act(r) == r for r in s))
        h = {r: act(r) for r in pool}
        check(set(h.values()) == pool)
        yield h


def lines():
    # Fix two symbols. On the other coordinate take one sign per position.
    out = []
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        for a, b in product(range(8), repeat=2):
            for pattern in range(16):
                p = [0] * 3
                p[j] = a
                p[k] = b
                v = []
                for l in range(4):
                    p[i] = l + 4 * ((pattern >> l) & 1)
                    v.append(64 * p[0] + 8 * p[1] + p[2])
                check(all(dot(grid[x], grid[y]) > 4 for x, y in combinations(v, 2)))
                out.append(v)
    return out


cliques = lines()


def records():
    wt = defaultdict(list)
    n = 0
    with lzma.open(Path(__file__).with_name("tables.xz"), "rt") as f:
        for line in f:
            a = list(map(int, line.split()))
            k = a[0]
            s = tuple(a[1 : k + 1])
            d, size = a[k + 1 : k + 3]
            check(d > 0 and len(a) == k + 3 + 2 * size and 3 <= k <= 16)
            check(all(0 <= p < 384 for p in s))
            check(all(p in adj[q] for p, q in combinations(s, 2)))
            c, e = allowance(s)
            check(c <= e)
            available = (1 << 512) - 1
            for p in s:
                available &= allowed[p]
            val = [0] * 512
            cost = 0
            for h, w in zip(a[k + 3 :: 2], a[k + 4 :: 2]):
                check(0 <= h < len(cliques) and w > 0)
                cost += w
                for j in cliques[h]:
                    val[j] += w
            check(all(x >= d or not (available >> j & 1) for j, x in enumerate(val)))
            # The cardinality on a layer is an integer.
            check(cost < d * (128 - 8 * k + c))
            wt[s[:3]].append(s[3:])
            n += size
    print("verified covers", sum(map(len, wt.values())), "nonzero prices", n)
    return wt


def verify():
    wt = records()
    S = seeds()
    check(set(S) == set(wt))
    for s in S:
        pool = set.intersection(*(adj[i] for i in s))
        covered = set()
        group = list(stabilizers(s, pool))
        for t in wt[s]:
            check(set(t) <= pool and len(set(t)) == len(t))
            for g in group:
                covered.add(tuple(sorted(g[i] for i in t)))
        total = need = 0

        def visit(t, u):
            nonlocal total, need
            total += 1
            c, e = allowance(s + t)
            if c <= e:
                check(t in covered)
                need += 1
            while u:
                v = min(u)
                u.remove(v)
                visit(t + (v,), u & adj[v])

        visit((), set(pool))
        check(need == len(covered))
        print(
            s,
            "group",
            len(group),
            "pool",
            len(pool),
            "extensions",
            total,
            "covered",
            need,
            "records",
            len(wt[s]),
        )
    print("PASS")


if __name__ == "__main__":
    verify()
