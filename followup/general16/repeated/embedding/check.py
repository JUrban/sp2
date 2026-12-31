"""Exact checks for extension.tex.  Standard Python 3, no imports from the project."""

from fractions import Fraction as Q
from itertools import product, permutations, combinations
from math import comb


def moments():
    for n in range(1, 20):
        j = n - 16
        for ell in (0, 2):
            assert 6 + min(0, Q(n - 16, 4)) > Q(n + 2 * ell, 4)
        scalar_2 = 4 * comb(n, 2) - 2 * n * (2 * (n - 8) - 8)
        assert scalar_2 == 2 * n * (23 - n)
        for count in (0, 1, 2):
            roots = scalar_2 + 2 ** (8 - j) * count
            trace = 2 * roots + 2 ** (7 - j) * count * Q(j, 4)
            assert trace == n * (4 * (23 - n) + 2 ** (5 - j) * count)
        for k, rmax in [(1, 2), (2, 6), (3, 14)]:
            if not (1 <= n - k <= 16):
                continue
            directions = k - int(n >= 18)
            assert 4 * (23 - n) * directions > 2 * rmax
    # S^2 cap bound 2/(1-sqrt(3)/2) < 15.
    assert 4 * 13**2 > 3 * 15**2
    print("moment and trace calculations through rank 19 OK")
    # Independent trace checks on model lattices. The shadow for n=18
    # in the last example has two vectors on the A1 component.
    for n, R, S in [
        (8, 240, 0),
        (12, 264, 0),
        (14, 252, 0),
        (15, 240, 0),
        (16, 224, 0),
        (16, 480, 1),
        (17, 204, 0),
        (18, 308, 2),
        (18, 180, 0),
        (19, 216, 2),
    ]:
        assert R == 2 * n * (23 - n) + 2 ** (24 - n) * S

    for h in (14, 30):
        types = [(i, f"A{i}") for i in range(1, 17) if i + 1 == h]
        types += [(i, f"D{i}") for i in range(4, 17) if 2 * i - 2 == h]
        types += [(i, f"E{i}") for i, nr in [(6, 72), (7, 126), (8, 240)] if nr == i * h]

        def components(d, low=0):
            if d == 0:
                yield ()
            for j in range(low, len(types)):
                r, t = types[j]
                if r <= d:
                    for rem in components(d - r, j):
                        yield (t,) + rem

        print("roots / rank", h, "components", list(components(16)))

    # Check A17 using integer numerators for its discriminant pairing.
    glue = (0, 6, 12)
    assert all(i * j % 18 == 0 for i, j in product(glue, repeat=2))
    dual = [i for i in range(18) if all(i * j % 18 == 0 for j in glue)]
    assert dual == list(range(0, 18, 3))
    assert min(Q(i * (18 - i), 18) for i in dual if i) == Q(5, 2)
    assert 18 // len(glue) ** 2 == 2
    print("rank 17 counterexample determinant 2, dual minimum 2")


def integral(p, alpha):
    # Integral of u^alpha p(1-u)^2
    return sum(
        Q(a * b, (alpha + i + j + 1) * comb(alpha + i + j, alpha))
        for i, a in enumerate(p)
        for j, b in enumerate(p)
    )


def finite():
    p = [0, 1, 1, 14]
    ratio = 4 * integral([i * p[i] for i in range(1, len(p))], 8) / integral(p, 7)
    assert ratio == Q(23760, 193) < Q(25, 2) * Q(314, 100) ** 2
    print("torus quotient", ratio)


def plus(X, Y):
    return tuple(x + y for x, y in zip(X, Y))


def minus(X, Y):
    return tuple(x - y for x, y in zip(X, Y))


def block(x, half, parity):
    # Squared distance times four to D8 + half * s + parity * v.
    y = [a - half for a in x]
    n = sum(a % 2 for a in y)
    if n:
        return n
    return 4 * ((sum(y) // 2 - parity) % 2)


def torus(x):
    return min(block(x[:8], i, j) + block(x[8:], j, i) for i, j in product(range(2), repeat=2))


def odd():
    # 0,v,s,c encoded by 0,1,2,3
    costs = [0, 1, 2, 2]
    allowed = [
        p
        for p in permutations(range(4))
        if p[0] == 0 and all(costs[i] + costs[p[i]] > 2 for i in [1, 2, 3])
    ]
    assert len(allowed) == 4

    # Deep differences up to the two parity bits in lift representatives.
    def rep(n, p):
        x = [1] * n + [0] * (8 - n)
        x[0] += 2 * p
        return tuple(x)

    holes = []
    for a, b, i, j in product(range(9), range(9), range(2), range(2)):
        x = rep(a, i) + rep(b, j)
        t = torus(x)
        assert t <= 8
        if t == 8:
            holes.append((a, b, i, j))
            assert sum(v * v for v in x) % 4 == 0
            assert torus(plus(x, x)) == 0
            assert (a, b) == (4, 4) or (a in [0, 8] and b in [0, 8])
    print("deep half-grid patterns (two weights, two parities)", holes)
    # All maximal independent choices of word classes. Complement by taking
    # representatives with the low bit zero. Independent here means that
    # their sign rows are mutually orthogonal.
    words = [i for i in range(0, 256, 2) if i.bit_count() == 4]

    def maxima(c, ws):
        if not ws:
            yield c
            return
        for w in ws:
            yield from maxima(c + (w,), [x for x in ws if (x ^ w).bit_count() == 4])

    mx = set(tuple(sorted(c)) for c in maxima((0,), words))
    assert {len(c) for c in mx} == {8}
    print(len(mx), "maximal lists containing zero, all of size 8")

    def signword(a):
        return tuple((a & b).bit_count() % 2 for b in range(8))

    # A nonaffine matching of the two eight-element lists.
    match = (0, 1, 2, 3, 4, 5, 7, 6)
    p = rep(0, 1) * 2
    sites = [
        plus(signword(i) + signword(match[i]), (0,) * 16 if j == 0 else p)
        for i, j in product(range(8), range(2))
    ]
    assert sites[0] == (0,) * 16
    assert {torus(minus(x, y)) for x, y in combinations(sites, 2)} == {8}

    def stabilizer(A):
        return [v for v in A if all(any(torus(minus(plus(x, v), y)) == 0 for y in A) for x in A)]

    assert p in stabilizer(sites)
    assert stabilizer(sites[:-1]) == [sites[0]]
    print(
        "M-cosets with pairwise squared distance 2, stabilizer sizes",
        [(k, len(stabilizer(sites[:k]))) for k in (16, 15)],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    moments()
    finite()
    odd()
