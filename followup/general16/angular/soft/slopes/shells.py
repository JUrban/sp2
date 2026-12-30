"""Independent shell counts, common contacts, and rational first variations."""

from collections import Counter
from fractions import Fraction as Q
from functools import reduce
from itertools import combinations, product
from math import prod
from operator import xor


def theta():
    N = Counter()
    for b in [0, 1]:
        C = Counter({(0, 0): 1})
        for i in range(16):
            D = Counter()
            for (s, k), n in C.items():
                for j in range(-6 + b, 7, 2):
                    if s + j * j <= 48:
                        D[s + j * j, k ^ ((i + 16) if ((j - b) // 2) % 2 else 0)] += n
            C = D
        for (s, k), n in C.items():
            if k == 0:
                assert s % 8 == 0
                N[s // 4] += n
    assert N == {0: 1, 4: 4320, 6: 61440, 8: 522720, 10: 2211840, 12: 8960640}
    print("Theta through squared length 12", sorted(N.items()))
    return N


def contacts():
    for i in range(16):
        for j in [4, -4]:
            yield tuple(j * int(i == k) for k in range(16))
    for B in combinations(range(16), 4):
        if not reduce(xor, B):
            for signs in product([-2, 2], repeat=4):
                z = [0] * 16
                for i, w in zip(B, signs):
                    z[i] = w
                yield tuple(z)
    for v in product([-1, 1], repeat=16):
        if not reduce(xor, (i + 16 for i, w in enumerate(v) if w < 0), 0):
            yield v


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def rows():
    U = list(contacts())
    assert len(set(U)) == len(U) == 4320
    assert all(dot(u, u) == 16 for u in U)
    for i in (0, 32, len(U) - 1):
        a = U[i]
        V = [u for u in U if dot(a, u) == 0]
        Z = [u for u in U if dot(a, u) == 8]
        assert len(V) == 1710 and len(Z) == 280
        c = Counter(2 + sum(dot(v, z) == 8 for z in Z) for v in V)
        assert c == {14: 1680, 30: 30}
        print("Orthogonal pairs, support", sum(t != 0 for t in a), sorted(c.items()))


def moment(s, j):
    return prod(Q(4 * s * (2 * i + 1), 16 + 2 * i) for i in range(j))


def Rprime(d):
    t = 4 - Q(d, 2)
    a = [t + 4, t + 4, t, t - 1, t + 1, t - 2, t + 2]
    return -sum(prod(a[:i] + a[i + 1 :]) for i in range(len(a))) / Q(92160)


def charges(N):
    nu = {4: 280, 6: 1024, 8: 1710, 10: 1024, 12: 280, 16: 1}
    for s, V in [(4, [1710, 1024, 280, 0, 1]), (6, [1260, 1080, 378, 72])]:
        for j in range(4):
            assert sum(
                (1 if k == 0 else 2) * t * k ** (2 * j) for k, t in enumerate(V)
            ) == 4320 * moment(s, j)
    assert 4320 * nu[6] == 72 * N[6]
    assert N[8] == 4320 + 518400 and 4320 * 1680 == 14 * 518400
    assert 4320 * nu[10] == 2 * N[10]
    assert 4320 * nu[12] == 2 * 604800
    dc = {d: 4320 * n * d * Rprime(d) for d, n in nu.items()}
    assert dc == {4: -45360, 6: 43200, 8: -41040, 10: 25920, 12: -15120, 16: 0}
    assert sum(dc.values()) == -32400 and dc[6] + dc[10] == 69120
    print("Chord derivatives in dilation", [(d, int(v)) for d, v in dc.items()])
    print("Positive", 69120, "signed", -32400)
    print("Per unit total contact stretch", Q(-32400, 17280))
    old = 4320 * (-8 + Q(2, 80))
    new = 4320 * (-8 + Q(2, 50))
    assert old == -34452 and new == -Q(171936, 5)
    print("Diagonal slopes", old, new)
    scale = 8 * Q(24576, 5)
    signed = (sum(dc.values()) - new) / scale - 1
    assert signed == -Q(3889, 4096)
    print("Signed balance divided by 8C", signed)
    credit = Q(256, 6**5) + Q(1, 160)
    assert Rprime(6) > credit / 72
    base = dc[6] + dc[10] - old - scale
    # Maximal negative changes, each unit normalized to squared dilation.
    lower = base / scale
    upper = (
        lower
        + sum(
            (abs(Rprime(d)) - (credit / 72 if d == 6 else 0)) * 4320 * nu[d] * a
            for d, a in [(6, 10), (8, 8), (10, 16), (12, 4)]
        )
        / scale
    )
    assert lower == Q(26771, 16384) and upper == Q(20223193, 3981312)
    assert upper < Q(51, 10)
    print("Unsigned balance divided by 8C in", lower, upper)


if __name__ == "__main__":
    assert __debug__
    N = theta()
    charges(N)
    rows()
