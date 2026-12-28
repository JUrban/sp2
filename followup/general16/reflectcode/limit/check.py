"""Integer audit of the eight-site perturbation. Standard Python."""

from collections import Counter
from itertools import combinations, product
from pathlib import Path
from functools import reduce
from operator import xor

Z = [
    list(map(int, r.split()))
    for r in Path(__file__).with_name("matrix.txt").read_text().splitlines()
]
pi = [0, 7, 6, 3, 2, 4, 1, 5]
C = {i + 8 * pi[i] for i in range(8)}
V = set(range(64))
A = {x ^ y for x in C for y in C}
R = {x for x in V if bool(x & 7) != bool(x >> 3)}
D = V - A - R


def span(C):
    H = {0}
    for c in C:
        H |= {x ^ c for x in H}
    return H


def price(v):
    # v is twice a vector of squared length four.
    assert sum(x * x for x in v) == 16
    return sum(a * sum(b * c for b, c in zip(v, row)) for a, row in zip(v, Z) if a)


def shells():
    for i in range(16):
        for s in (-4, 4):
            w = [0] * 16
            w[i] = s
            yield 0, w
    for B in combinations(range(16), 4):
        if sum(i < 8 for i in B) % 2:
            continue
        b = reduce(xor, (i if i < 8 else 8 * (i - 8) for i in B), 0)
        for t in product((-2, 2), repeat=4):
            w = [0] * 16
            for i, s in zip(B, t):
                w[i] = s
            yield b, w
    for x in range(256):
        if x.bit_count() % 2:
            continue
        for y in range(256):
            if y.bit_count() % 2:
                continue
            u = x + 256 * y
            b = reduce(xor, (i if i < 8 else 8 * (i - 8) for i in range(16) if u >> i & 1), 0)
            yield b, [1 - 2 * (u >> i & 1) for i in range(16)]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    assert len(Z) == 16 and all(len(r) == 16 for r in Z)
    assert Z == list(map(list, zip(*Z)))
    trace = sum(r[i] for i, r in enumerate(Z))
    radius = max(sum(map(abs, r)) for r in Z)
    assert trace == 284 and radius == 164
    print("Z trace and maximum absolute row sum", trace, radius)
    assert (284 - 4) * 4096 > 16 * 165**2
    assert span(C) == V and reduce(xor, C) == 0
    assert all({x ^ v for x in C} != C for v in V - {0})
    assert len(A) == 29 and len(R) == 14 and len(D) == 21 and R.isdisjoint(A)
    assert {i ^ 8 * i for i in range(8)}.isdisjoint(R)
    subs = {tuple(sorted(span(T))) for T in combinations(V - {0}, 3) if reduce(xor, T)}
    assert len(subs) == 1395
    assert all(set(H) - A for H in subs)
    print("Label counts", len(C), len(A), len(R), len(D))
    print("All", len(subs), "three-spaces meet the excluded labels after perturbation.")
    values = {x: [] for x in V}
    for a, v in shells():
        values[a].append(price(v))
    print("Vectors of squared length four", sum(map(len, values.values())))
    assert all(values.values())
    cost = {x: min(z) for x, z in values.items()}
    for name, Q in (("Allowed", A), ("Extra", D)):
        print(name, sum(len(values[x]) for x in Q), "signed vectors")
        print(name, "minima by label", sorted(Counter(cost[x] for x in Q).items()))
    assert min(cost[x] for x in A) == 4
    assert max(cost[x] for x in D) <= -4
    print("Exact shortest distances and all 21 extra exclusions passed.")
