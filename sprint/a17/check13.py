"""Finite cut check for five D13 shifts. Standard library only."""
from itertools import combinations
from collections import Counter

EDGES = tuple(combinations(range(5), 2))
CUTS = tuple(tuple(int((i in s) != (j in s)) for i, j in EDGES)
             for k in (1, 2) for s in combinations(range(5), k))


def compositions(total, size):
    if size == 1:
        yield (total,)
    else:
        for i in range(total + 1):
            for tail in compositions(total - i, size - 1):
                yield (i,) + tail


def lists_of_columns(p):
    threshold = tuple(8 - int(i < p <= j) for i, j in EDGES)
    slack = 78 - sum(threshold)
    for s in range(slack // 2 + 1):
        for singles in compositions(s, 5):
            n = 13 - s
            for extra in compositions(slack - 2*s, 10):
                h = tuple(t + e for t, e in zip(threshold, extra))
                residual = [d - singles[i] - singles[j]
                            for d, (i, j) in zip(h, EDGES)]
                degree = [sum(r for r, e in zip(residual, EDGES) if i in e) - 2*n
                          for i in range(5)]
                twice = [degree[i] + degree[j] - r
                         for (i, j), r in zip(EDGES, residual)]
                if any(x < 0 or x % 2 for x in twice):
                    continue
                columns = singles + tuple(x // 2 for x in twice)
                assert sum(columns) == 13
                assert h == tuple(sum(a*b for a, b in zip(row, columns))
                                  for row in zip(*CUTS))
                yield h, [cut for cut, count in zip(CUTS, columns) if count]


def connected_vertices(start, pairs):
    vertices = {start}
    for _ in range(4):
        for i, j in pairs:
            if i in vertices or j in vertices:
                vertices.update((i, j))
    return vertices


def check(h, cuts):
    chosen = {e for e, d in enumerate(h) if d <= 8}
    while True:
        old = chosen.copy()
        endpoints = {i for e in chosen if h[e] == 7 for i in EDGES[e]}
        chosen = {e for e in chosen if endpoints.issuperset(EDGES[e])}
        for cut in cuts:
            diff = [EDGES[e] for e in chosen if cut[e]]
            chosen = {e for e in chosen
                      if EDGES[e][1] in connected_vertices(EDGES[e][0], diff)}
        if old == chosen:
            break

    seven = [EDGES[e] for e in chosen if h[e] == 7]
    assert seven and connected_vertices(seven[0][0], seven) == endpoints
    for bit in cuts:
        for test in CUTS:
            agreeing = sum(test[e] for e in chosen if not bit[e])
            differing = sum(test[e] for e in chosen if bit[e])
            assert agreeing <= 3*differing
    return len(chosen), len(seven)


def main():
    for p in (1, 2):
        counts = Counter(check(h, cuts) for h, cuts in lists_of_columns(p))
        print("Smaller group", p, "lists", sum(counts.values()))
        print("Counts by edges and sevens", dict(sorted(counts.items())))
        assert sum(counts.values()) == {1: 15, 2: 110}[p]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    main()
