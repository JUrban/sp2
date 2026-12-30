"""Supplementary checks for Free heights over a fifteen-dimensional grid."""

import importlib.util
from pathlib import Path
from itertools import combinations, product
from collections import Counter

source = Path(__file__).resolve().parents[2] / "defect/cardinal/mean/cubes/check.py"
spec = importlib.util.spec_from_file_location("codes", source)
codes = importlib.util.module_from_spec(spec)
spec.loader.exec_module(codes)


def delete(x, i):
    return (x & ((1 << i) - 1)) + ((x >> (i + 1)) << i)


def projections(c):
    points = 0
    links = 0
    for i in range(16):
        short = [{delete(x, i) for x in c if (x >> i) % 2 == s} for s in (0, 1)]
        assert all(len(q) == 1024 for q in short)
        for q in short:
            for j in range(15):
                assert sum((x >> j) % 2 for x in q) == 512
        allpoints = short[0] | short[1]
        assert len(allpoints) == 2048
        close = {x ^ (1 << j) for x in allpoints for j in range(15)}
        assert len(close) == 2048 * 15 and not (close & allpoints)
        points += 2048
        for bit, q in enumerate(short):
            for x in q:
                for a, b in combinations(range(15), 2):
                    y = x ^ (1 << a) ^ (1 << b)
                    assert y not in allpoints
                # Check all triples on one interval per axis below
            z = min(q)
            other = short[bit ^ 1]
            triples = [u for u in combinations(range(15), 3) if z ^ sum(1 << j for j in u) in other]
            assert len(triples) == 35
            counts = Counter(pair for u in triples for pair in combinations(u, 2))
            assert len(counts) == 105 and set(counts.values()) == {1}
            links += 1
    print("Projected vertices", points, "sampled triple systems", links)


def holes(c):
    # Test the punctured-code equalities for all choices of the second bit.
    short = {x for x in c if x < (1 << 15)}
    for j in range(15):
        projected = {delete(x, j) for x in short}
        leaves = {x ^ (1 << k) for x in projected for k in range(14)}
        missing = set(range(1 << 14)) - (projected | leaves)
        assert len(missing) == 1024
        adj = Counter(x ^ (1 << k) for x in missing for k in range(14))
        assert set(adj) == leaves and set(adj.values()) == {1}
    v = [int(x in short) for x in range(1 << 15)]
    for j in range(15):
        for x in range(1 << 15):
            if (x >> j) % 2:
                continue
            y = x ^ (1 << j)
            v[x], v[y] = v[x] + v[y], v[x] - v[y]
    powers = Counter()
    for x, w in enumerate(v):
        powers[x.bit_count()] += w * w
    powers = {i: x // (1024**2) for i, x in powers.items() if x}
    assert powers == {0: 1, 7: 15, 8: 15, 15: 1}
    print("All 15 punctures checked, squared normalized coefficient totals", powers)


def paths(c):
    masks = set()
    mixed_by_center = {}
    for x in c:
        blocks = tuple(y ^ x for y in c if (y ^ x).bit_count() == 4)
        mixed = [b for b in blocks if b >> 15]
        hor = [b for b in blocks if b < 1 << 15]
        assert len(mixed) == 35 and len(hor) == 105
        masks.add(tuple(sorted(blocks)))
        mixed_by_center[x] = set(mixed)
    for x in c:
        for b in (y ^ x for y in c if (y ^ x).bit_count() == 4 and not ((y ^ x) >> 15)):
            # This word is relative to the opposite endpoint, whose system may differ.
            assert all(
                (b ^ m) in mixed_by_center[x ^ b]
                for m in mixed_by_center[x]
                if (b & m).bit_count() == 2
            )
    for blocks in masks:
        mixed = {b for b in blocks if b >> 15}
        assert all(any((b >> i) % 2 for b in mixed) for i in range(15))
        for b in blocks:
            if b >> 15:
                continue
            assert sum((b & m).bit_count() == 2 for m in mixed) == 6
    print("Checked horizontal two-step paths in", len(masks), "distinct block systems.")


def openings():
    # Coordinates on the three positions of an arbitrary triple and the vertical.
    base = (0, 0, 0, 0)
    top = (0, 0, 0, 2)
    ys = [t + (1,) for t in product((-1, 1), repeat=3)]

    def edge(p, q, w):
        for j in range(4):
            a[(q, j)] += w * (q[j] - p[j])
            a[(p, j)] -= w * (q[j] - p[j])

    a = Counter()
    edge(base, top, -4)
    for y in ys:
        edge(base, y, 1)
        edge(y, top, 1)
    for y, z in combinations(ys, 2):
        if sum((u - v) ** 2 for u, v in zip(y, z)) == 4:
            edge(y, z, -1)
    assert not any(a.values())
    print("Vertical contact identity checked coefficient by coefficient.")


if __name__ == "__main__":
    assert __debug__
    for c in [codes.code(16), codes.nonlinear()]:
        projections(c)
        holes(c)
        paths(c)
    openings()
