"""Verify the coverage and the last two classes by the inner windows."""

from collections import Counter
import sys
from itertools import combinations
from cases import Q

sys.path.insert(0, "../../../../../sparsegrid/kiss")
from check import points, label, dot

if not __debug__:
    raise RuntimeError("Enable assertions")


def read(path):
    for line in open(path):
        c, j, *rest = line.split()
        assert len(rest) in [8, 9]
        assert int(j) in (0, 1)
        T = tuple(map(int, rest[:8]))
        yield (int(c), int(j), T), rest[8:]


def degree(T, t):
    return (
        sum(u != t and not Q[u ^ t] for u in T),
        sum((u ^ v ^ w) == t for u, v, w in combinations(set(T) - {t}, 3)),
    )


def check_cases(paths):
    rows = dict(read(paths[0]))
    assert len(rows) == 118242 and all(not b for b in rows.values())
    counts = Counter()
    left = set()
    for k, b in read(paths[1]):
        assert rows.pop(k) == [] and b in (["one"], ["joint"], ["none"])
        counts[b[0]] += 1
        if b == ["none"]:
            left.add(k)
    assert not rows
    print(
        "tasks",
        sum(counts.values()),
        "resolved",
        counts["one"] + counts["joint"],
        "left",
        len(left),
    )
    assert len(left) == 6
    D = set()
    for c, j, T in sorted(left):
        print("left", c, j, *T)
        D.add(tuple(sorted(degree(T, t) for t in (1, 16))))
    print("possible (even, plane) degrees", sorted(D))
    # For any remaining squared-distance-five pair the even degrees
    # of its two phases (in all eight allowed labels) must be on this list.
    return sorted({T for c, j, T in left}), D


def check_last(T, D, contacts):
    # Doubled coordinates at the normalized endpoints.
    x = (2, 2) + (0,) * 14
    y = (-1, 0) * 8
    w = tuple(b - a for a, b in zip(x, y))
    assert dot(w, w) == 20
    roots = [(v, 16 * f + b) for a, v in points(2) for f, b in (label(a, v),)]
    inside = [p for p in contacts if dot(p, w) == 12]
    assert len(inside) == 30 and len(roots) == 4320
    # An outer point in this test must touch x. It has even difference
    # from x, and is at squared distance five from y only in a degree type
    # that survived the first proof. In class 51 no other odd difference works.
    A = [t for t in T if t != 1 and not Q[t ^ 1]]
    S = [t for t in A if not Q[t ^ 16]]
    for t in A:
        if S and t not in S:
            assert tuple(sorted([degree(T, t), degree(T, 16)])) not in D
    assert len(S) in (0, 2) and all(Q[i ^ j] for i, j in combinations(S, 2))
    table = Counter()
    forced = set()
    for p in inside:
        W = {0} | {t for r, t in roots if dot(p, r) == 8}
        assert len(W) == 16
        if any((u ^ v) in W and Q[u ^ 1] != Q[v ^ 1] for u, v in combinations(T, 2)):
            continue
        L = []
        for t in S:
            Z = []
            for r, l in roots:
                if l == (1 ^ t) and dot(p, r) == -4:
                    h = tuple(a + b for a, b in zip(p, r))
                    assert dot(h, h) == 16 and dot(h, p) == 12
                    if dot(h, w) <= 10:
                        Z.append(h)
            L.append(Z)
        sizes = tuple(map(len, L))
        table[sizes] += 1
        if S:
            assert sorted(sizes) == [7, 8]
            forced.update(next(Z for Z in L if len(Z) == 8))
    assert sum(table.values()) > 0
    print(
        "labels", T, "common", S, "lists", sorted(table.items()), "forced", len(forced)
    )
    if S:
        bad = [(v, w) for v, w in combinations(sorted(forced), 2) if dot(v, w) > 8]
        assert bad
        print("conflicts", len(bad), "example", *bad[0])


if __name__ == "__main__":
    L, D = check_cases(sys.argv[1:])
    contacts = [p for a, p in points(4) if not any(label(a, p))]
    assert len(contacts) == 4320
    for T in L:
        check_last(T, D, contacts)
    print("All excluded.")
