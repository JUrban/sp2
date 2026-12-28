"""Small exact examples exercising the pair partition, including ties.
Additional tests of the proof. Not used for the numerical certificate.
"""

from collections import Counter
from itertools import combinations, product
from fractions import Fraction as Q


def line(x):
    return min(x, tuple(-v for v in x))


def out(x, y):
    return {line(tuple(v + k * w for v, w in zip(x, y))) for k in (-1, 1)}


def run(name, family, norm):
    pts = {line(x) for x in family if any(x) and norm(x) < 6}
    X = {x for x in pts if norm(x) < 4}
    Y = pts - X
    assert min(map(norm, pts)) >= 1
    assert all(norm(z) >= 4 for x, y in combinations(X, 2) for z in out(x, y))

    def outputs(x, y):
        a, b = sorted(out(x, y), key=lambda t: (norm(t), t))
        assert norm(a) + norm(b) == 2 * (norm(x) + norm(y))
        return a, b

    terms = Counter()
    angles = Counter()
    triangles = Counter()
    kinds = Counter()
    companions = Counter()

    def K(x, y):
        angles[frozenset([x, y])] += 1

    for x in X:
        terms[x] += 1
        z = line(tuple(2 * v for v in x))
        terms[z] += 1
        if z in Y:
            K(x, z)
            kinds["double"] += 1
    for x, y in combinations(X, 2):
        K(x, y)
        a, b = outputs(x, y)
        assert a in Y or norm(a) >= 6
        companions[a] += 1
        companions[b] += 1
        assert norm(a) < 8
        terms[b] += 1
        if norm(b) < 8:
            terms[a] += 1
        kinds[
            4
            if b in Y
            else 5
            if a in Y and norm(b) < 8
            else 6
            if norm(b) < 8
            else 7
            if a in Y
            else 8
        ] += 1
        for z in {a, b} & Y:
            K(x, z)
            K(y, z)
    for y, z in combinations(Y, 2):
        K(y, z)
        x, b = outputs(y, z)
        if x in X:
            for u, v in [(y, z), (z, y)]:
                a, d = outputs(x, u)
                if a == v:
                    K(x, u)
                else:
                    assert d == v and norm(v) >= norm(x) + norm(u)
            if norm(y) == norm(x) + norm(z) or norm(z) == norm(x) + norm(y):
                kinds["tie"] += 1
            kinds["XYY"] += 1
        elif x in Y:
            triangles[frozenset((x, y, z))] += 1
        else:
            assert norm(x) >= 6
            kinds["YY"] += 1
    assert all(val == 3 and len(x) == 3 for x, val in triangles.items())
    kinds["YYY"] += len(triangles)
    for x in X:
        for y in Y:
            a, b = outputs(x, y)
            if norm(a) >= 6:
                kinds["XY"] += 1
                K(x, y)
    assert angles == Counter(frozenset(p) for p in combinations(pts, 2))
    assert all(z == 1 for z in terms.values())
    assert all(norm(x) >= 4 for x in terms.keys() - X)
    kinds["repeat"] += sum(z > 1 for z in companions.values())
    print(name, len(X), len(Y), len(angles), len(terms), dict(kinds))
    return kinds


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    c = Counter()
    for d in (
        (1, 3, 4, 4),
        (Q(4, 3), Q(8, 3), 4, 5),
        (2, 2, 2, 2),
        (3, 3, 3, 3),
        (Q(5, 2),) * 4,
        (Q(9, 4),) * 4,
        (Q(11, 4),) * 4,
    ):
        c.update(
            run(
                "axes",
                product(range(-2, 3), repeat=4),
                lambda x: sum(u * v * v for u, v in zip(d, x)),
            )
        )
    for d in (3, Q(15, 4)):
        c.update(
            run(
                "oblique",
                product(range(-2, 3), repeat=2),
                lambda x: d * (x[0] ** 2 + x[1] ** 2) + x[0] * x[1],
            )
        )
    # Body-centred cubic, and an extension by an orthogonal direction.
    for d in ((1, 1, 1, 6), (Q(5, 4), 1, 1, 4)):
        B = [x for x in product(range(-2, 3), repeat=4) if x[0] % 2 == x[1] % 2 == x[2] % 2]
        c.update(run("body", B, lambda x: sum(u * v * v for u, v in zip(d, x))))
    print("Totals", dict(c))
    for k in ["tie", "repeat", "double", "XY", "YY", "XYY", "YYY", 4, 5, 6, 7, 8]:
        assert c[k] > 0, k
