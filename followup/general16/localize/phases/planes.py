"""Integer checks for the four types of aligned binary planes.

All vectors here are doubled in the paper's integral scale.
The dot() function returns the paper's scalar product.
"""

from collections import Counter
from itertools import combinations, product
from functools import reduce
from operator import xor

if not __debug__:
    raise RuntimeError("Enable assertions.")

I = range(16)
Z = (0,) * 16


def sign(i, j):
    return 1 - 2 * ((i & j).bit_count() % 2)


def add(*xs):
    return tuple(map(sum, zip(*xs, strict=True)))


def neg(x):
    return tuple(-i for i in x)


def dot(x, y):
    v = sum(a * b for a, b in zip(x, y, strict=True))
    assert v % 4 == 0
    return v // 4


def dist(x, y):
    d = add(x, neg(y))
    return dot(d, d)


e = [tuple(4 * int(i == j) for j in I) for i in I]
f = [tuple(sign(i, j) for j in I) for i in I]
U = e + list(map(neg, e))
V = f + list(map(neg, f))


def walsh(x):
    return tuple(dot(x, w) for w in f)


def cube(z, a, p, c, r):
    assert dot(a, p) == dot(c, r) == 0
    assert [dot(u, v) for u in (a, p) for v in (c, r)] == [-1, -1, -1, 1]
    return [
        add(z, *(v for v, t in zip((a, p, c, r), bits, strict=True) if t))
        for bits in product((0, 1), repeat=4)
    ]


def hyperbolic():
    # 0 and 5, followed by the branch at 12 and the three forced steps.
    b, r = e[0], f[0]
    t = add(b, r)
    x = add(b, neg(e[1]))
    C = cube(Z, neg(e[1]), b, neg(f[1]), r)
    assert C[12] == x and C[5] == t
    assert walsh(C[3]) == C[12] and {walsh(v) for v in C} == set(C) and walsh(t) == t
    D = cube(t, b, neg(e[1]), neg(f[1]), neg(r))
    E = cube(x, neg(e[2]), b, neg(f[3]), r)
    F = cube(t, e[5], neg(b), f[11], neg(r))
    assert D[5] == x and dist(D[3], Z) == 6
    assert E[5] == D[12] == add(t, x) and dist(E[3], t) == 6
    assert F[5] == Z and dist(F[3], x) == 6
    assert dist(E[11], F[11]) == 6
    allc = [C, D, E, F] + [list(map(walsh, Y)) for Y in [D, E, F]]
    dd = {(i, j): dist(C[i], C[j]) for i, j in combinations(I, 2)}
    for A in allc:
        assert all(dist(A[i], A[j]) == d for (i, j), d in dd.items())
    print("seven cubes", len(set().union(*map(set, allc))), "distinct positions")
    bad = [(1 << i) + (1 << j) for (i, j), d in dd.items() if d < 8]
    profile = Counter()
    marked = []
    for m in range(1 << 16):
        if any(m & b == b for b in bad):
            continue
        profile[m.bit_count()] += 1
        if m.bit_count() == 4 and (m & 33) == 33:
            marked.append(tuple(i for i in I if m >> i & 1))
    assert max(profile) == 4
    assert set(marked) == {(0, 3, 5, 12), (0, 3, 5, 14), (0, 5, 11, 12)}
    print("cube spectrum", sorted(profile.items()), "marked", sorted(marked))

    # K_U=2D. K_V=Walsh(K_U). Test the two transversals.
    def inK(x):
        return all(v % 4 == 0 for v in x) and sum(x) % 8 == 0

    assert all(not inK(add(x, neg(y))) for x, y in combinations(V, 2))
    assert all(not inK(walsh(add(x, neg(y)))) for x, y in combinations(U, 2))
    T = [add(u, v) for u, v in product(U, V)]
    assert len(set(T)) == 1024
    assert Counter(dot(t, t) for t in T) == {6: 512, 10: 512}
    print("1024 distinct simultaneous representatives")


def signed_shell(B):
    T = [add(u, v) for u, v in product(U, B) if dot(u, v) == -1]
    assert len(set(T)) == len(T) == 512
    return T


def integer_shell(delta):
    support = {0, 1, 2, 4, 8, 15}
    words = [{i for i in I if a * sign(i, j) == 1} for a in [-1, 1] for j in I]
    sets = [support ^ B for B in words if len(support ^ B) == 6]
    assert len(sets) == 16
    T = []
    for S in sets:
        assert reduce(xor, S) == 0
        for s in product([-2, 2], repeat=6):
            if sum(s) % 8 != delta:
                continue
            x = [0] * 16
            for i, t in zip(sorted(S), s, strict=True):
                x[i] = t
            T.append(tuple(x))
    assert len(set(T)) == len(T) == 512
    return T


def radical():
    B = integer_shell(4)
    B1 = set(integer_shell(0))
    cnt = Counter()
    for b in B:
        good = [a for a in U if dot(a, b) == 2]
        assert len(good) == 6
        for a, p in product(good, repeat=2):
            if a == p:
                continue
            d = add(b, neg(p))
            assert d in B1 and dist(a, d) == 6
            cnt[a, p] += 1
    assert len(cnt) == 32 * 30 and set(cnt.values()) == {16}
    print("two nonsingular differences: ordered signed axis pairs", len(cnt), "extensions", 16)


def anisotropic():
    B = signed_shell(V)
    T = integer_shell(4)
    B1 = [tuple(v * (-1 if i in {0, 1, 2, 4, 8, 15} else 1) for i, v in enumerate(y)) for y in V]
    D = set(signed_shell(B1))
    pairs = Counter()
    types = Counter()
    for b in B:
        C = [c for c in T if dot(b, c) == 3]
        assert len(C) == 40
        assert all(add(b, neg(c)) in D for c in C)
        # Exact identity A^2=8I-2A+4J for the 40-vertex graph.
        A = [sum((dot(c, p) == 0) << i for i, p in enumerate(C)) for c in C]
        assert all(a.bit_count() == 12 for a in A)
        for i, j in combinations(range(40), 2):
            edge = A[i] >> j & 1
            assert (A[i] & A[j]).bit_count() == 4 - 2 * edge
            if C[i] < C[j]:
                pair = (C[i], C[j])
            else:
                pair = (C[j], C[i])
            pairs[pair] += 1
    for v, w in combinations(T, 2):
        k = dot(v, w)
        cnt = pairs[min(v, w), max(v, w)]
        if k == 2:
            assert cnt == 8
        types[k, cnt] += 1
    print("three nonsingular differences: all 512 graphs (40,12,2,4)")
    print("pairs by product and common neighbors", sorted(types.items()))


if __name__ == "__main__":
    hyperbolic()
    radical()
    anisotropic()
    print("PASS")
