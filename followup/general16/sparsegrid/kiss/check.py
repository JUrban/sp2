"""Arithmetic checks for contact stars on the reciprocal Barnes-Wall grid.

Use doubled coordinates for both shells. Python 3.10+ standard library.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import reduce
from itertools import combinations, product
from operator import xor


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def word(I, digits):
    u = [0] * 16
    for i, d in zip(I, digits, strict=True):
        u[i] = d
    return tuple(u)


def bits(x):
    return sum((t % 2) << i for i, t in enumerate(x))


def planes():
    for a in range(1, 16):
        for b in (0, 1):
            yield a, tuple(i for i in range(16) if (a & i).bit_count() % 2 == b)


def points(r):
    # Squared lengths r=2 or 4 in G. The first entry tracks the affine slope.
    if r == 4:
        for i in range(16):
            for d in (-4, 4):
                yield 0, word([i], [d])
        for signs in product([-1, 1], repeat=16):
            if sum(signs) % 4 == 0:
                yield 0, signs
    for I in combinations(range(16), r):
        for signs in product([-2, 2], repeat=r):
            yield 0, word(I, signs)
    for a, H in planes():
        other = sorted(set(range(16)) - set(H))
        for signs in product([-1, 1], repeat=8):
            if sum(signs) % 4:
                if r == 4:
                    u = list(word(H, signs))
                    for i in H:
                        v = u.copy()
                        v[i] *= 3
                        yield a, tuple(v)
                continue
            if r == 2:
                yield a, word(H, signs)
            else:
                u = list(word(H, signs))
                for i, j in combinations(other, 2):
                    for x, y in product([-2, 2], repeat=2):
                        u[i], u[j] = x, y
                        yield a, tuple(u)
                    u[i] = u[j] = 0


def label(a, u):
    return a, reduce(xor, (i for i, v in enumerate(u) if (v // 2) % 2), 0)


def cells():
    frames = defaultdict(list)
    for a, v in points(2):
        frames[label(a, v)].append(v)
    assert len(frames) == 135
    axes = {}
    for key, F in frames.items():
        assert key != (0, 0)
        assert len(set(F)) == len(F) == 32
        assert all(dot(x, x) == 8 and tuple(-t for t in x) in F for x in F)
        lines = [x for x in F if x < tuple(-t for t in x)]
        assert len(lines) == 16 and all(dot(x, y) == 0 for x, y in combinations(lines, 2))
        axes[key] = lines
    print(len(frames), "orthogonal frames of roots")

    base = set()
    other = Counter()
    for a, x in points(4):
        assert dot(x, x) == 16 and sum(x) % 4 == 0
        key = label(a, x)
        if key == (0, 0):
            base.add(x)
        else:
            assert sorted(abs(dot(x, v)) for v in axes[key]) == [0] * 8 + [4] * 8
            other[key] += 1
    assert len(base) == 4320
    assert len(other) == 135 and set(other.values()) == {3840}
    assert sum(other.values()) == 518400
    print(
        len(base),
        "lattice contacts and",
        sum(other.values()),
        "external candidates, all with eight incidences",
    )
    for i in range(16):
        assert sum(u[i] for u in base) == 0
        for j in range(16):
            assert sum(u[i] * u[j] for u in base) == (4320 if i == j else 0)

    v = (0, 0, 0, 0, 0, 0, 0, 0, 1, -1, -1, -1, -1, -1, -1, -3)
    w = (1, 0, 0, -1, 0, -1, -1, -2, 1, 0, 0, -1, 0, -1, -1, -2)
    assert dot(v, w) == 10
    aff = {bits(word(H, [1] * 8)) for _, H in planes()}
    for x, y in ((v, w), (w, v)):
        assert sum(x) % 4 == 0 and bits(x) in aff and dot(x, x) == 16
        F = [u for u in base if dot(x, u) == 12]
        assert sorted(dot(y, u) for u in F) == [4] + [8] * 7
    print("Both directions of the squared-distance-three example verified")


def estimates():
    # Lower bounds on squared volumes from the elementary weight argument.
    pi = Q(314, 100)
    D = [Q(1), Q(16, 9)]
    for r in range(2, 9):
        D.append(D[-2] * (2 * pi / (r + 2)) ** 2)
    assert D[3] * Q(3, 2) ** 3 > 4
    assert 2 * Q(3, 4) * Q(15, 8) ** 2 > 4
    for r in range(3, 9):
        low = D[r] if r > 3 else Q(4)
        upper = max(
            [Q(4, r) ** r] + [Q(2, 3 * j) ** j * Q(14, 3 * (r - j)) ** (r - j) for j in range(1, r)]
        )
        assert low > upper
        if r >= 5:
            assert D[r] > Q(16, 3 * r) ** r
            assert D[r] > [2, Q(3, 2), 1, Q(3, 5)][r - 5]
        print("rank", r, "gap between rational product bounds positive")
    hits = []
    for v in range(-2, 2):
        for e in range(5):
            if e * e != 8 - 4 * v - 3 * v * v:
                continue
            u, w = Q(2 - v - e, 2), Q(2 - v + e, 2)
            assert u.denominator == w.denominator == 1
            assert u * w - v * v == -1 and u + v + w == 2
            assert max(u + 4 * v + 4 * w, u - 2 * v + w) == 8
            hits.append(tuple(map(int, (u, v, w))))
    assert sorted(hits) == [(0, -1, 3), (0, 1, 1), (1, -2, 3)]
    print("indefinite triples", hits)
    assert 70 > 8 * (3 + 2 * Q(9, 4)) and Q(9, 4) ** 2 > 5
    assert 42 > 8 * (2 + 3)
    assert all(17 * k != 28 for k in range(-2, 3))


if __name__ == "__main__":
    estimates()
    cells()
