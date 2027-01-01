"""Small binary check for the six singular cases. No dependencies."""

from itertools import combinations

if not __debug__:
    raise RuntimeError("Assertions required")


def q(x):
    return ((x >> 4) & x).bit_count() % 2


def check(T):
    assert 0 in T
    P = [t for t in T if q(t)]
    C = set(T) - set(P) - {0}
    assert len(P) in (1, 2)
    L = []
    for z in range(256):
        H = [t for t in T if q(t ^ z)]
        if (
            len(H) == 1
            and z not in T
            and all(z != H[0] ^ x ^ y for x, y in combinations(T, 2) if H[0] not in [x, y])
        ):
            L.append((H[0], z))
    assert any(h == 0 for h, z in L)
    edges = {(x, y) for x, y in combinations(C, 2) if q(x ^ y)}
    triples = [
        U for U in combinations(sorted(C), 3) if all(q(x ^ y) for x, y in combinations(U, 2))
    ]
    assert len(edges) == 6 and len(triples) == 2 and not set(triples[0]).intersection(triples[1])
    assert len(C) in (6, 7)
    frames = []
    for t in P:
        F = sorted({z ^ t for h, z in L if q(t ^ h)})
        assert len(F) >= 2
        assert all(s and not q(s) for s in F)
        if len(P) == 2:
            assert any(q(a ^ b) for a, b in combinations(F, 2))
        frames.append((t, F))
    print(triples, frames)


if __name__ == "__main__":
    rows = [l.split() for l in open("open9") if l.startswith("no-positive ")]
    assert len(rows) == 6
    for r in rows:
        check(list(map(int, r[2:])))
