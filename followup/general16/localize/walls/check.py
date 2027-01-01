"""Verify the four-phase interface calculations, using doubled integer coordinates."""

from collections import Counter
from itertools import product, combinations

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


def trade():
    basis = x, U[2], y, V[2]
    B = [add(zero, *(v for v, t in zip(basis, bits) if t)) for bits in product((0, 1), repeat=4)]

    def phase(i):
        return ((i >> 2).bit_count() % 2) + 2 * ((i & 3).bit_count() % 2)

    scores = {
        "T": ([0, 4, 6, 14], [(1, 15)], [(0, 14)]),
        "V": ([1, 9, 11, 15], [(0, 14)], [(1, 15)]),
        "F": ([1, 4, 6, 15], [(0, 11), (0, 14), (9, 14)], [(1, 6), (1, 15), (4, 15)]),
    }
    bad = [
        (1 << j) + (1 << k)
        for j, k in combinations(range(16), 2)
        if dot(add(B[j], neg(B[k])), add(B[j], neg(B[k]))) < 8
    ]
    profile = Counter()
    for mask in range(65536):
        if any(mask & h == h for h in bad):
            continue
        z = [(mask >> j) & 1 for j in range(16)]
        vals = []
        for singles, plus, minus in scores.values():
            total = (
                sum(z[i] for i in singles)
                + sum(z[i] * z[j] for i, j in plus)
                - sum(z[i] * z[j] for i, j in minus)
            )
            assert total in [0, 1]
            vals.append(total)
        profile[mask.bit_count()] += 1
    print("independent windows", sorted(profile.items()))
    for recipe, vec in [
        ([(1, "T"), (3, "T")], add(x, neg(U[2]))),
        ([(0, "F"), (1, "F"), (1, "T"), (2, "V")], add(x, neg(U[2]), y, y)),
    ]:
        linear = Counter()
        pairs = Counter()
        moment = [zero] * 4
        for anchor, kind in recipe:
            singles, plus, minus = scores[kind]
            for i in singles:
                a = anchor ^ phase(i)
                linear[a] += 1
                moment[a] = add(moment[a], P[anchor], B[i])
            for coef, terms in [(1, plus), (-1, minus)]:
                for i, j in terms:
                    a, b = anchor ^ phase(i), anchor ^ phase(j)
                    assert a != b
                    if a > b:
                        i, j, a, b = j, i, b, a
                    pairs[a, b, add(B[j], neg(B[i]))] += coef
        assert [linear[i] for i in range(4)] == [len(recipe)] * 4
        assert not any(pairs.values())
        target = 1 if len(recipe) == 2 else 3
        assert add(moment[target], neg(moment[0])) == vec
        print("trade", recipe, "flux numerator times two", vec)


def walls():
    assert len(C) == 512 and {dot(u, u) for u in C} == {6}
    assert sorted(Counter(dot(s, u) for u in C).items()) == [
        (-6, 1),
        (-2, 135),
        (0, 240),
        (2, 135),
        (6, 1),
    ]
    # At height zero in the index lattice the forbidden double-to-double
    # steps are d+u and -d+u. Single to double or double to single can
    # never conflict there. The second label is column zero modulo five.
    T = [u for u in C if dot(u, s) == 0]
    assert set(dot(u, d) for u in T) == {-2, 2}
    assert {col(add(d, u)) for u in T} == {(0, 2), (0, 3)}
    z = [add(U[2 * i], V[2 * j + 1]) for i, j in [(1, 1), (2, 2), (7, 7), (11, 15), (15, 11)]]
    assert all(v in T for v in z) and add(*z) == d
    steps = [add(d, neg(v)) for v in z[:3]] + [add(neg(d), neg(v)) for v in z[3:]]
    assert add(*steps) == zero
    print("pentagon steps", list(map(col, steps)))
    moves = {}
    shells = [(), U, V, C]
    for i, j in combinations(range(4), 2):
        pairs = {col(add(P[i], neg(P[j]), v)) for v in shells[i ^ j]}
        moves[i, j] = pairs
        print("phase", i, j, "forbidden steps", sorted(pairs))

    def verify(rows):
        width = len(rows)

        def occupancy(k, l):
            if k < 0:
                return [0]
            if k >= width:
                return [3]
            return {"a": [0], "c": [3], "d": [1, 2]}[rows[k][l % 5]]

        for k in range(-6, width + 6):
            for l in range(5):
                for (i, j), pairs in moves.items():
                    if i not in occupancy(k, l):
                        continue
                    for a, b in pairs:
                        assert j not in occupancy(k + a, l + b)
        print("savings in fifths", sum(row.count("d") for row in rows), *rows)

    verify(["ddaaa"])
    verify(["daaaa", "dacac", "dacac", "dcccc"])


if __name__ == "__main__":
    trade()
    walls()
