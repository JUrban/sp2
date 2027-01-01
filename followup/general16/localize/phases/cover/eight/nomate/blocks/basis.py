from itertools import combinations


def q(x):
    return ((x >> 4) & x).bit_count() % 2


def beta(x, y):
    return q(x) ^ q(y) ^ q(x ^ y)


def span(T):
    U = {0}
    for t in T:
        U |= {x ^ t for x in U}
    return frozenset(U)


def planes():
    # breadth first using even moves or all singular spaces by extension
    cur = {frozenset({0})}
    for _ in range(4):
        nxt = set()
        for u in cur:
            for x in range(1, 256):
                if x not in u and all(q(x ^ v) == 0 for v in u):
                    nxt.add(u | frozenset(x ^ v for v in u))
        cur = nxt
    assert len(cur) == 270
    return sorted(tuple(sorted(u)) for u in cur if len({v >> 4 for v in u}) in (1, 4, 16))


W = planes()
assert len(W) == 135


def rows():
    for w in W:
        bs = set()
        for r in range(256):
            row = tuple(beta(r, d) for d in w)
            if row in bs:
                continue
            bs.add(row)
            yield [d + 256 * beta(r, d) for d in w[1:]]
        assert len(bs) == 16


def mask():
    L = [0] * 512
    for i, w in enumerate(rows()):
        for d in w:
            L[d] |= 1 << i
    return L


if __name__ == "__main__":
    from random import Random

    a = list(rows())
    Random(0).shuffle(a)
    for w in a:
        print(*w)
