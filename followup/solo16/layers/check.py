"""Small exact checks for the layer argument. No optimization or external packages."""

from collections import Counter
from itertools import combinations, product


def need(statement):
    if not statement:
        raise ArithmeticError("failed comparison")


def q(x):
    return ((x >> 4) & x).bit_count() & 1


def b(x, y):
    return q(x ^ y) ^ q(x) ^ q(y)


def span(elements):
    a = {0}
    for v in elements:
        if v in a:
            continue
        a |= {x ^ v for x in a}
    return a


def ovoids(labels):
    adj = {v: {u for u in labels if b(u, v)} for v in labels}

    def extend(candidates, partial):
        if len(partial) == 9:
            yield partial
            return
        while len(candidates) + len(partial) >= 9:
            v = candidates.pop()
            yield from extend(candidates & adj[v], partial + (v,))

    yield from extend(set(labels), ())


def generators(labels):
    spaces = {frozenset([0])}
    for _ in range(4):
        spaces = {
            u.union(x ^ y for y in u)
            for u in spaces
            for x in labels
            if x not in u and all(not b(x, y) for y in u)
        }
    return spaces


def check_polar():
    roots = {v for v in range(256) if q(v)}
    sing = set(range(1, 256)) - roots
    need(len(roots) == 120 and len(sing) == 135)
    need({len({y ^ x for x in roots} & roots) for y in range(1, 256)} == {56})
    o = list(ovoids(sing))
    single = Counter(v for group in o for v in group)
    double = Counter(tuple(sorted(pair)) for group in o for pair in combinations(group, 2))
    need(len(single) == 135 and len(set(single.values())) == 1)
    need(len(double) == 135 * 64 // 2 and len(set(double.values())) == 1)
    need(8 * double.most_common(1)[0][1] == single.most_common(1)[0][1])
    need(all(len(span(g)) == 256 for g in o))
    print(
        "Ovoids",
        len(o),
        "per label",
        single.most_common(1)[0][1],
        "per adjacent pair",
        double.most_common(1)[0][1],
    )
    perp = {x: {y for y in range(256) if not b(x, y)} for x in range(256)}
    counts = {len(perp[r] & perp[s] & roots) for r, s in combinations(roots, 2)}
    need(counts == {32, 36})
    need({len(perp[x] & sing) for x in sing} == {71})
    bounds = []
    for m in range(2, 8):
        j = 1 + (m - 1).bit_length()
        need(64 - 7 * m > 2 ** (7 - j))
        bounds.append((m, 64 - 7 * m, 2 ** (7 - j)))
    print("Excluded (multiplicity, required, available)", bounds)
    gen = generators(sing)
    need(len(gen) == 270)
    triples = {
        frozenset(y for y in g if not b(y, t)) for g in gen for t in range(256) if t not in g
    }
    need({len(t) for t in triples} == {8})
    need({len(sing.intersection(*(perp[y] for y in t))) for t in triples} == {23})
    need({len(sing.intersection(*(perp[y] for y in g))) for g in gen} == {15})
    need(120 - 7 * 6 > 71 and 120 - 7 * 13 > 23)
    need(len(span(((2**15 - 1) ^ (1 << i)) for i in range(15))) == 2**14)
    print("Totally singular 3-spaces and 4-spaces", len(triples), len(gen))
    return gen


def check_roots():
    # Coordinates are doubled. A root has squared length eight here.
    roots = set(product([-1, 1], repeat=8))
    roots = {v for v in roots if sum(v) % 4 == 0}
    for i, j in combinations(range(8), 2):
        for a, b0 in product([-2, 2], repeat=2):
            roots.add(tuple(a if k == i else b0 if k == j else 0 for k in range(8)))
    need(len(roots) == 240)
    for r in roots:
        adj = {s for s in roots if sum(a * c for a, c in zip(r, s)) == 4}
        need(len(adj) == 56)
        need({tuple(a - c for a, c in zip(r, s)) for s in adj} == adj)
    print("Root graph checked on 240 vertices of degree 56.")


def check_example(gen):
    # Partition by the upper four bits apart from two classes, which
    # are repartitioned by the lowest bit.
    def color(x):
        return x >> 4 if x >> 4 >= 2 else x & 1

    def valid(flat):
        s = min(flat)
        need(frozenset(v ^ s for v in flat) in gen)

    sets = [{x for x in range(256) if color(x) == k} for k in range(16)]
    perm = [2, 1, 0, *range(3, 16)]
    rows = [sets[perm[color(x)]] for x in range(256)]
    cols = [{x for x in range(256) if y in rows[x]} for y in range(256)]
    for flat in rows + cols:
        valid(flat)
    need(len({frozenset(z ^ min(s) for z in s) for s in rows}) == 2)
    need(len({frozenset(z ^ min(s) for z in s) for s in cols}) == 2)
    cells = {256 * x + y for x in range(256) for y in rows[x]}
    origin = min(cells)
    need(len(cells) == 4096 and len(span(v ^ origin for v in cells)) > 4096)
    print("Nonlinear array verified with two fiber orientations in each factor.")


if __name__ == "__main__":
    check_roots()
    check_example(check_polar())
