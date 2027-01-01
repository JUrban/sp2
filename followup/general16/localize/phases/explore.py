"""Verify the four-phase interface calculations, using doubled integer coordinates."""

from collections import Counter
from itertools import product, combinations, permutations

if not __debug__:
    raise RuntimeError("Enable assertions")


def add(*xs):
    return tuple(map(sum, zip(*xs, strict=True)))


def neg(x):
    return tuple(-i for i in x)


def dot(x, y):
    v = sum(a * b for a, b in zip(x, y, strict=True))
    assert v % 4 == 0
    return v // 4


def col(x):
    assert x[0] % 2 == 0 and dot(s, x) % 2 == 0
    return dot(s, x) // 2, x[0] // 2


U = [tuple(4 * e * (i == j) for j in range(16)) for i in range(16) for e in [1, -1]]
V = [
    tuple(e * (-1) ** ((j & k).bit_count()) for j in range(16)) for k in range(16) for e in [-1, 1]
]
C = {add(u, v): (i, j) for i, u in enumerate(U) for j, v in enumerate(V) if dot(u, v) == -1}
x = U[0]
y = V[0]
s = add(x, y)
d = add(x, neg(y))
zero = (0,) * 16
P = [zero, x, y, s]


basis = x, U[2], y, V[2]
B = [add(zero, *(v for v, t in zip(basis, bits) if t)) for bits in product((0, 1), repeat=4)]


def phase(i):
    return ((i >> 2).bit_count() % 2) + 2 * ((i & 3).bit_count() % 2)


scores = {
    "T": ([0, 4, 6, 14], [(1, 15)], [(0, 14)]),
    "V": ([1, 9, 11, 15], [(0, 14)], [(1, 15)]),
    "F": ([1, 4, 6, 15], [(0, 11), (0, 14), (9, 14)], [(1, 6), (1, 15), (4, 15)]),
}

D = {(i, j): dot(add(B[i], neg(B[j])), add(B[i], neg(B[j]))) for i in range(16) for j in range(16)}


def actions():
    for perm in permutations([1, 2, 4, 8]):
        image = [sum(perm[i] for i in range(4) if j >> i & 1) for j in range(16)]
        for t in range(16):
            p = [v ^ t for v in image]
            if all(D[p[i], p[j]] == d for (i, j), d in D.items()):
                yield p


def score(m, p, k):
    singles, plus, minus = scores[k]
    z = lambda i: (m >> p[i]) & 1
    return (
        sum(map(z, singles))
        + sum(z(i) * z(j) for i, j in plus)
        - sum(z(i) * z(j) for i, j in minus)
    )


def masks():
    bad = [(1 << i) + (1 << j) for (i, j), d in D.items() if i < j and d < 8]
    for m in range(65536):
        if not any(m & b == b for b in bad):
            yield m


def bits(m):
    return [i for i in range(16) if m >> i & 1]


def main():
    A = list(actions())
    print(len(A), Counter(D.values()))
    M = list(masks())
    for types in ["T", "F", "TVF"]:
        Q = [m for m in M if all(score(m, p, k) == 1 for k in types for p in A)]
        print(
            types,
            len(Q),
            Counter(
                (
                    m.bit_count(),
                    len({phase(i) for i in bits(m)}),
                    sum(D[i, j] == 10 for i, j in combinations(bits(m), 2)),
                )
                for m in Q
            ),
        )
        if types == "TVF":
            for m in Q[:35]:
                print(bits(m), list(map(phase, bits(m))))


if __name__ == "__main__":
    main()
