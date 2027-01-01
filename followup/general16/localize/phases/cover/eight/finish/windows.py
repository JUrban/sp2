"""Verify the contact windows and match all residual binary configurations.

Usage: python3 -IS windows.py residual
No nonstandard packages. No optimization mode.
"""

from functools import reduce, lru_cache
from operator import xor
from itertools import combinations
from collections import Counter, defaultdict
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")


def q(x):
    return ((x >> 4) & x).bit_count() & 1


def apply(columns, x):
    return reduce(xor, (v for i, v in enumerate(columns) if (x >> i) & 1), 0)


def dependencies(t):
    return frozenset(i for i in range(1, 256) if not i.bit_count() % 2 and not apply(t, i))


def fingerprint(e, rel):
    return (
        len(rel),
        tuple(sorted(sum(row) for row in e)),
        tuple(sorted(k.bit_count() for k in rel)),
    )


def table(t):
    return tuple(tuple(q(a ^ b) for b in t) for a in t)


def isometric(e, rel, f, other):
    # Test affine equivalence by relabeling the eight points.
    if len(rel) != len(other):
        return False

    def vertex(i, e, rel):
        return (sum(e[i]), sorted(s.bit_count() for s in rel if (s >> i) & 1))

    avail = [[i for i in range(8) if vertex(i, f, other) == vertex(j, e, rel)] for j in range(8)]

    def dfs(order):
        j = len(order)
        if j == 8:
            images = {sum(1 << order[i] for i in range(8) if (s >> i) & 1) for s in rel}
            return images == other
        return any(
            dfs(order + (i,))
            for i in avail[j]
            if i not in order and all(e[j][k] == f[i][b] for k, b in enumerate(order))
        )

    return dfs(())


@lru_cache(None)
def candidates(x):
    # Twice the vectors at squared distance two from the contact midpoint.
    f, b = divmod(x, 16)
    assert f
    coords = [j for j in range(16) if ((j ^ b) & f).bit_count() % 2 == 0]
    assert len(coords) == 8
    out = []
    for k in range(1, 8, 2):
        for neg in combinations(coords, k):
            if reduce(xor, neg) != b:
                continue
            out.append((sum((1 << i) for i in coords), sum(1 << i for i in neg)))
    assert len(set(out)) == 16
    return tuple(out)


def check_window(positions):
    # Build conflicts by signed overlap of the two eight-sets.
    vectors = [v for x in positions if x >> 4 for v in candidates(x)]
    assert len(set(vectors)) == len(vectors)
    n = len(vectors)
    nonedge = []
    for a, b in vectors:
        positive = 0
        for j, (c, d) in enumerate(vectors):
            common = a & c
            product = common.bit_count() - 2 * (common & (b ^ d)).bit_count()
            if product > 0:
                positive |= 1 << j
        nonedge.append(positive)
    # No 17 pairwise nonpositive vectors. At each node remove as many
    # pairwise-positive sets as the current target minus one. Any larger
    # solution has a first remaining vertex. Branch on it.
    steps = 0

    def exclude(pool, target):
        nonlocal steps
        steps += 1
        assert target > 0
        if pool.bit_count() < target:
            return
        rest = pool
        for _ in range(target - 1):
            choices = rest
            while choices:
                u = choices & -choices
                rest ^= u
                choices &= nonedge[u.bit_length() - 1] & rest
            if not rest:
                return
        while rest:
            u = rest & -rest
            rest ^= u
            pool ^= u
            exclude(pool & ~nonedge[u.bit_length() - 1], target - 1)

    exclude((1 << n) - 1, 17)
    return steps


def verify_placement(t, placement, typ):
    b, *columns = placement
    assert len(columns) == 8 and all(0 <= x < 256 for x in placement)
    image = [apply(columns, x) for x in range(256)]
    assert len(set(image)) == 256 and all(q(x) == q(y) for x, y in enumerate(image))
    count = len(set(y >> 4 for y in image[:16]))
    r = count.bit_length() - 1
    assert count == 1 << r and r % 2 == typ
    return check_window([image[x] ^ b for x in t])


def main(residual):
    catalog = defaultdict(list)
    nodes = []
    hit = Counter()
    for i, line in enumerate(Path("placements").read_text().splitlines()):
        numbers = list(map(int, line.split()))
        assert len(numbers) == 26
        t = numbers[:8]
        assert len(set(t)) == 8 and all(0 <= x < 256 for x in t)
        for typ in range(2):
            start = 8 + typ * 9
            nodes.append(verify_placement(t, numbers[start : start + 9], typ))
        e, rel = table(t), dependencies(t)
        catalog[fingerprint(e, rel)].append((i, e, rel))
    print(
        "contact windows", len(nodes), "nodes", sum(nodes), "largest tree", max(nodes), flush=True
    )
    byrank = Counter()
    dep = {}
    for line in open(residual):
        r, p, l, *t = map(int, line.split())
        assert len(t) == len(set(t)) == 8 and all(0 <= x < (1 << r) for x in t)

        def value(x):
            z = (x & l).bit_count()
            for a, (i, j) in enumerate(combinations(range(r), 2)):
                if (p >> a) & (x >> i) & (x >> j) & 1:
                    z += 1
            return z & 1

        e = tuple(tuple(value(a ^ b) for b in t) for a in t)
        if tuple(t) not in dep:
            dep[tuple(t)] = dependencies(t)
        rel = dep[tuple(t)]
        assert len(rel) + 1 == 1 << (7 - r)
        for i, f, other in catalog[fingerprint(e, rel)]:
            if isometric(e, rel, f, other):
                hit[i] += 1
                break
        else:
            raise AssertionError(line)
        byrank[r] += 1
    assert len(hit) * 2 == len(nodes) == 154
    print("covered", sum(hit.values()), "by rank", dict(sorted(byrank.items())))
    print("all", len(hit), "representatives used")


if __name__ == "__main__":
    main(sys.argv[1])
