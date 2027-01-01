"""296 and 280 common contacts. Exact checks with doubled coordinates."""

from itertools import combinations as choose, product
from collections import Counter


def block_codes():
    # A cyclic model of the 132 hexads. Bit 11 is the fixed letter.
    blocks = set()
    for b in (47, 115, 155, 213, 233, 331):
        for i in range(11):
            a = ((b << i) | (b >> (11 - i))) & 2047
            t = a + 2048
            blocks.update((t, 4095 ^ t))
    assert len(blocks) == 132 and all(b.bit_count() == 6 for b in blocks)
    assert all((s ^ t).bit_count() >= 4 for s, t in choose(blocks, 2))
    assert all(sum(x & b == x for b in blocks) == 1 for x in range(4096) if x.bit_count() == 5)
    A = set(blocks)
    for i in range(0, 12, 2):
        A.update((3 << i, 4095 ^ (3 << i)))
    assert len(A) == 144 and all(x.bit_count() % 2 == 0 and 4095 ^ x in A for x in A)
    assert min((x ^ y).bit_count() for x, y in choose(A, 2)) == 4
    return sorted(A)


def vector(*terms):
    v = [0] * 16
    for i, s in terms:
        v[i] = s
    return tuple(v)


def axes():
    return [vector((15, s)) for s in (-2, 2)]


def check296():
    W = block_codes()
    Y = [tuple(1 - 2 * (w >> i & 1) for i in range(12)) + (0,) * 4 for w in W]
    for j in range(3):
        for i in range(6):
            for a, b, c in product((-2, 2), repeat=3):
                Y.append(vector((i, a), (6 + (i + j) % 6, b), (12 + j, c)))
    Y.extend([(0,) * 12 + q + (0,) for q in product((-2, 2), repeat=3)])
    # In these coordinates the even lattice is D12^+ + Z^4 restricted to even norms.
    assert len(Y) == len(set(Y)) == 296
    Z = axes() + Y
    # In packing units use periods twice each coordinate unit.
    reps = {tuple(t % 4 for t in y) for y in Z}
    assert len(reps) == 164
    dist = lambda t: min(t % 4, (-t) % 4) ** 2
    for a, b in choose(reps, 2):
        q = sum(dist(x - y) for x, y in zip(a, b))
        assert q >= 16 and q % 8 == 0
    # Translate and rotate to D16^+. The last four coordinates are changed
    # by a normalized order-four Hadamard matrix sending e_16 to 1/2.
    H = ((-1, -1, 1, 1), (-1, 1, -1, 1), (1, -1, -1, 1), (1, 1, 1, 1))
    for a in Z:
        u = [x - y for x, y in zip(a, axes()[0])]
        h = [sum(x * y for x, y in zip(row, u[12:])) for row in H]
        assert all(t % 2 == 0 for t in h)
        z = u[:12] + [t // 2 for t in h]
        assert len({x % 2 for x in z}) == 1 and sum(z) % 4 == 0
    print("Cyclic hexads and 144 sign words checked")
    print("296 construction, period classes", len(reps))
    measure(Y)
    return sorted(reps)


def check280():
    # Seven Fano triples and a round robin of seven matchings on eight vertices.
    F = {(a, b, c) for a, b, c in choose(range(1, 8), 3) if a ^ b ^ c == 0}
    assert len(F) == 7
    Y = [vector(*zip(v, q)) for v in F for q in product((-2, 2), repeat=3)]
    for j in range(7):
        for x, y in [(7, j)] + [((j + i) % 7, (j - i) % 7) for i in range(1, 4)]:
            for a, b, c in product((-2, 2), repeat=3):
                Y.append(vector((8 + x, a), (8 + y, b), (j + 1, c)))
    assert len(Y) == len(set(Y)) == 280
    v = vector((0, -2))
    Z = [v, vector((0, 2))] + Y
    for a in Z:
        assert (sum(a[:8]) + 2) % 4 == sum(a[8:]) % 4 == 0
    print("280 construction in E8 squared")
    measure(Y, 0)


def measure(Y, e=15):
    sq = lambda a, b: sum((x - y) ** 2 for x, y in zip(a, b))
    for v in Y:
        assert v[e] == 0 and sum(x * x for x in v) == 12
        assert tuple(-t for t in v) in Y
        for sign in (-2, 2):
            assert sq(v, vector((e, sign))) == 16
    count = Counter(sq(a, b) for a, b in choose(Y, 2))
    assert all(k % 8 == 0 and k >= 16 for k in count)
    print("Unordered squared distances", sorted((k // 4, c) for k, c in count.items()))


def further():
    # The other three norm-four types. Store the sites doubled.
    def test(name, z, X, kind):
        def belongs(x):
            return sum(x) % 4 == 0 and len({t % 2 for t in x}) == 1

        assert len(X) == len(set(X)) == 280
        assert sum(t * t for t in z) == 16
        for a in X:
            assert sum(t * t for t in a) == 16
            assert sum((t - u) ** 2 for t, u in zip(z, a)) == 16
            assert tuple(t - u for t, u in zip(z, a)) in X
        for a in X + [z]:
            assert belongs(a) if kind == 1 else belongs(a[:8]) and belongs(a[8:])
        m = min(sum((u - v) ** 2 for u, v in zip(a, b)) for a, b in choose(X, 2))
        assert m == 16
        print(name, len(X), "checked")

    W = []
    for i, j, k in choose(range(1, 16), 3):
        if i ^ j ^ k:
            continue
        for s in product((-2, 2), repeat=3):
            W.append(vector((0, 2), *zip((i, j, k), s)))
    test("D16 coordinate", (4,) + (0,) * 15, W, 1)
    W = []
    for i, j, k, l in choose(range(16), 4):
        if i ^ j ^ k ^ l:
            continue
        a = vector(*[(h, 2) for h in (i, j, k, l)])
        W.extend((a, tuple(1 - t for t in a)))
    test("D16 half", (1,) * 16, W, 1)
    W = []
    for j in range(7):
        planes = [(7, j)] + [((j + i) % 7, (j - i) % 7) for i in range(1, 4)]
        for a, b in product(planes, repeat=2):
            x = vector(*[(i, 2) for i in a], *[(8 + i, 2) for i in b])
            W.extend((x, tuple(1 - t for t in x)))
    for k, i, t in product(range(2), range(1, 8), (-1, 1)):
        a = tuple(int(j // 8 == k) for j in range(16))
        r = tuple(t * (-1) ** ((j & i).bit_count()) for j in range(8))
        for y in (r + (0,) * 8, (0,) * 8 + r):
            W.append(tuple(x + z for x, z in zip(a, y)))
    test("E8 roots", (1,) * 16, W, 2)


if __name__ == "__main__":
    check296()
    check280()
    further()
