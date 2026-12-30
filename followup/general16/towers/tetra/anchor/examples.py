"""Exact examples and local counts for the partial contact graph.
No search for a packing is used in the proof. Standard library only.
"""

from collections import Counter
from itertools import combinations as choose, product
from math import comb


def masks():
    # Extended Hamming code, with coordinates indexed by four bits.
    syn = [0]
    for i in range(16):
        syn += [s ^ (16 + i) for s in syn]
    return {i for i, t in enumerate(syn) if not t}


def nonlinear():
    # Quadratic Boolean functions with affine additions.
    coeff = (0, 12, 22, 27, 39, 41, 53, 58)
    linear = [sum(((x & m).bit_count() & 1) << x for x in range(16)) for m in range(16)]
    cross = [a & b for a, b in choose([linear[1 << i] for i in range(4)], 2)]
    out = set()
    for q in coeff:
        word = 0
        for k, row in enumerate(cross):
            if q & (1 << k):
                word ^= row
        out.update(word ^ w ^ c for w in linear for c in [0, 65535])
    return out


def as_sets(code, w):
    return frozenset(
        frozenset(i for i in range(16) if v >> i & 1)
        for v in (w ^ u for u in code)
        if v.bit_count() == 4
    )


def check_graph(blocks, damaged):
    assert len(blocks) == 140
    assert Counter(frozenset(t) for b in blocks for t in choose(b, 3)) == Counter(
        frozenset(t) for t in choose(range(16), 3)
    )
    # Each common position at a block contains a pair of its indices
    # and a pair outside, apart from the eight exceptional positions.
    counts = Counter()
    losses = Counter()
    for B in blocks:
        if B in damaged:
            continue
        rel = [C for C in blocks if len(B & C) == 2]
        assert len(rel) == 36
        loss = 4 * len(damaged.intersection(rel))
        assert loss <= 24
        losses[loss] += 1
        for j in range(16):
            if j not in B:
                assert sum(j in C and C not in damaged for C in rel) >= 4
        for C in rel:
            # For a common point on C count the other common points
            # touching it. Compute by signed overlaps.
            degree = 4
            for D in rel:
                inside = len(C & D & B)
                outside = len((C & D) - B)
                for s in range(outside + 1):
                    if inside + 2 * s - outside == 2:
                        degree += comb(outside, s) * 2 ** (2 - outside)
            assert degree in (42, 43), degree
            counts[degree] += 1
    print("degree at ordinary common points", sorted(counts.items()))
    print("loss at retained blocks", sorted(losses.items()))


def direct(blocks, damaged):
    # Signed star represented by a dictionary from coordinates to integers.
    for keep in [blocks, blocks - damaged]:
        rows = [{i: 2 * s} for i in range(16) for s in (-1, 1)]
        rows += [dict(zip(sorted(b), v)) for b in keep for v in product((-1, 1), repeat=4)]
        degrees = Counter()
        common = Counter()
        for i in list(range(32)) + list(range(32, len(rows), 16)):
            x = rows[i]
            q = [y for y in rows if sum(a * y.get(k, 0) for k, a in x.items()) == 2]
            degrees[len(q)] += 1
            if len(x) == 1:
                continue
            assert len(q) in (128, 152)
            for y in q:
                d = sum(1 for z in q if sum(a * z.get(k, 0) for k, a in y.items()) == 2)
                special = len(y) == 1 or y.keys() == x.keys()
                common[special, d] += 1
                assert (d >= 51) == special
                if len(rows) == 2272 and special:
                    assert d == 75
        print(
            len(rows),
            "common neighbors",
            sorted(degrees.items()),
            "link degrees",
            sorted(common.items()),
        )


def seeds(full):
    U = set(min(tuple(sorted(t)) for t in full))
    seeds = set(sorted(U)[:3])
    fourth = min(set(range(16)) - U, key=lambda x: -sum(x in b and len(U & b) == 2 for b in full))
    assert sum(fourth in b and len(U & b) == 2 for b in full) >= 5
    seeds.add(fourth)

    def closure(X):
        X = set(X)
        while True:
            new = X.union(*(b for b in full if len(b & X) >= 3))
            if X == new:
                return X
            X = new

    X = closure(seeds)
    assert len(X) >= 8
    if len(X) < 16:
        seeds.add(min(set(range(16)) - X))
    assert len(closure(seeds)) == 16
    return len(seeds)


def main():
    H, D = masks(), nonlinear()
    assert len(H) == 2048 and min(v.bit_count() for v in H if v) == 4
    assert len(D) == 256 and D < H
    assert min((u ^ v).bit_count() for u, v in choose(D, 2)) == 6
    dist = Counter((u ^ v).bit_count() for u, v in choose(D, 2))
    assert dist == Counter({6: 112 * 128, 8: 30 * 128, 10: 112 * 128, 16: 128})
    print("distances in removed code", sorted(dist.items()))
    assert any((u ^ v) not in D for u in D for v in D)
    print("original code", len(H), "removed", len(D), "remaining", len(H - D))
    blocks = as_sets(H, 0)
    systems = Counter(as_sets(D, v) for v in H - D)
    print("seeds", sorted(Counter(seeds(blocks - D0) for D0 in systems).items()))
    for damaged in systems:
        assert len(damaged) == 20 and damaged < blocks
        assert Counter(frozenset(t) for b in damaged for t in choose(b, 2)) == Counter(
            frozenset(t) for t in choose(range(16), 2)
        )
    print(
        "families of 20 omitted blocks",
        len(systems),
        "multiplicities",
        sorted(Counter(systems.values()).items()),
    )
    assert 32 + 16 * (len(blocks) - 20) == 1952
    for damaged in list(systems)[:1]:
        check_graph(blocks, damaged)
        direct(blocks, damaged)
    print("PASS")


if __name__ == "__main__":
    assert __debug__
    main()
