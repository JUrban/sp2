"""Independent check of the E8 steps by tuple enumeration. Coordinates doubled."""

from itertools import product, combinations
from collections import Counter


def dot(a, b):
    v = sum(x * y for x, y in zip(a, b))
    assert v % 4 == 0
    return v // 4


def vectors(n):
    def rec(d, r, p):
        if not d:
            if r == 0:
                yield ()
            return
        for a in range(-4 + p, 5, 2):
            if a * a <= r:
                for v in rec(d - 1, r - a * a, p):
                    yield v + (a,)

    return [v for p in (0, 1) for v in rec(8, 4 * n, p) if sum(v) % 4 == 0]


R = vectors(2)
V = vectors(4)
assert (len(R), len(V)) == (240, 2160)

A = [(1, -1, -1, -1, -1, -1, -1, 1), (2, 2, 0, 0, 0, 0, 0, 0)]
for j in range(6):
    A.append(tuple(2 * ((i == j + 1) - (i == j)) for i in range(8)))


def code(r):
    return sum((dot(r, a) % 2) << j for j, a in enumerate(A))


def records():
    assert Counter(map(code, R)).most_common()[-1][1] == 2
    assert Counter(map(code, V)).most_common()[-1][1] == 16
    assert len(set(map(code, R + V))) == 255
    assert set(map(code, R)).isdisjoint(map(code, V))
    assert code((0,) * 8) == 0
    return {code(r): r for r in R + V}


def bits(xs):
    return sum(1 << j for j in xs)


def step(m):
    while m:
        b = m & -m
        yield b.bit_length() - 1
        m ^= b


def clique(m, d):
    if not d:
        return ()
    for i in step(m):
        if m.bit_count() < d:
            return
        m ^= 1 << i
        n = clique(m & link[i], d - 1)
        if n is not None:
            return (i,) + n


data = records()
link = [bits(i for i, s in enumerate(R) if dot(r, s) == 1) for r in R]
masks = {j: bits(i for i, s in enumerate(R) if dot(s, v) % 2 == 0) for j, v in data.items()}

if __name__ == "__main__":
    print("root vector and norm four vector counts", len(R), len(V))
    for j, v in data.items():
        assert masks[j].bit_count() == (128 if dot(v, v) == 2 else 112)
        if dot(v, v) == 2:
            assert sum(dot(r, v) == 0 for r in R) == 126
    counts = Counter()
    for i, j in combinations(data, 2):
        a, b = data[i], data[j]
        if not dot(a, b) % 2:
            continue
        n = 6 if dot(a, a) == dot(b, b) == 4 else 5
        K = masks[i] & masks[j]
        c = clique(K, n)
        assert c is not None and len(c) == n
        assert all(dot(R[t], x) % 2 == 0 for t in c for x in (a, b))
        assert all(dot(R[s], R[t]) == 1 for s, t in combinations(c, 2))
        counts[n + 1] += 1
    assert sum(counts.values()) == 255 * 64
    print("unordered pairs by required clique size", sorted(counts.items()))
    # Check the model for the first two weights in the E8 argument.
    for a in range(2):
        sums = Counter(
            (k * (k + 1) // 2 + a * u[-1]) % 2
            for u in product(range(2), repeat=6)
            for k in [sum(u)]
        )
        assert sums[1] == 28 + 8 * a
    print("six-dimensional nonsingular vector counts 28 and 36")
