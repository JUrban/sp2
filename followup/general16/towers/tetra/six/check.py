"""Exact supplementary checks for six.tex. Standard library only."""

from fractions import Fraction as F
from itertools import combinations as choose, product
from math import comb
from collections import Counter


def algebra():
    # Compare polynomials at six distinct integers.
    coef = [F(49, 300), F(6441, 14000), F(707, 1200), F(4909, 9000), F(8, 25), F(8, 63)]
    f = lambda x: (x - F(1, 2)) * (x + F(1, 5)) ** 2 * (x + F(3, 4)) ** 2
    for z in range(6):
        x = F(z)
        leg = [F(1), x]
        for j in range(1, 5):
            leg.append(((2 * j + 1) * x * leg[-1] - j * leg[-2]) / (j + 1))
        assert f(x) == sum(c * u for c, u in zip(coef, leg))
    assert min(coef) > 0 and f(1) / coef[0] == F(27, 2)
    assert 2**2 < 5
    for a in range(2):
        assert 4 * (6 - a) > 2 * (4 - a) + 12
    for a in range(4):
        q = comb(6 - a, 2) - (3 - a)
        diff = (12 - a) + q - 4 * (6 - a)
        assert diff == [0, -1, -1, 0][a]
    print("Legendre bound", f(1) / coef[0], "incidence slacks checked")
    assert 4 * 12 * 6 == 288 and 3 * 416 == 8 * 156 and 416 > 288
    assert 6 * 48 < 2 * 288 and 2 * 288 + 3 * 1056 == 3744


def code(n):
    w = [0]
    for i in range(n):
        w += [a ^ (n + i) for a in w]
    return {i for i, z in enumerate(w) if not z}


def switched(C):
    R = {0}
    for v in C:
        if v.bit_count() == 4 and v & 3 == 3:
            R |= {w ^ v for w in R}
    D = R | {w ^ 3 for w in C - R}
    assert any(v ^ w not in D for v in D for w in D)
    return D


def supports(C, u):
    return frozenset(v ^ u for v in C if (v ^ u).bit_count() == 4)


def check_six(N, blocks, mask):
    n = N - 3
    pairs = Counter()
    for b in blocks:
        size = (mask & b).bit_count()
        if size in (1, 2):
            for i, j in choose([i for i in range(N) if ((b & ~mask) >> i) & 1], 2):
                pairs[(i, j)] += 1 << size
    assert len(pairs) == comb(n, 2) and min(pairs.values()) == max(pairs.values()) == 6


def verify_vectors(N, C, adj, mask):
    blocks = adj[0]
    # Check all marked axial directions and paths from the origin.
    assert 0 in C
    vertical = [i for i in range(N) if (mask >> i) & 1]
    horizontal = [i for i in range(N) if i not in vertical]
    star = []
    for b in blocks:
        r = (mask & b).bit_count()
        if r not in (1, 2):
            continue
        row = [i for i in range(N) if (b >> i) & 1]
        for s in product([-1, 1], repeat=4):
            star.append(dict(zip(row, s)))
    M = Counter()
    for v in star:
        for i in v:
            for j in v:
                M[i, j] += v[i] * v[j]
    assert all(M[i, j] == 0 for i, j in choose(range(N), 2))
    H = {M[i, i] for i in horizontal}
    V = {M[i, i] for i in vertical}
    if N == 16:
        assert H == {288} and V == {544} and len(star) == 1344
        assert max(sum(i in a and j in a for a in star) for i, j in choose(horizontal, 2)) <= 48
    print("marked edges", len(star), "horizontal moments", sorted(H), "vertical", sorted(V))
    patterns = {}
    for support in set(adj.values()):
        signed = set()
        for d in support:
            if (mask & d).bit_count() not in (1, 2):
                continue
            bits = [i for i in vertical if (d >> i) & 1]
            for z in product([-1, 1], repeat=len(bits)):
                row = dict(zip(bits, z))
                signed.add((d & ~mask, tuple(row.get(i, 0) for i in vertical)))
        patterns[support] = signed
    # Test the perpendicular paths at one origin of each local block system.
    origins = {s: v for v, s in sorted(adj.items(), reverse=True)}
    for support, v in origins.items():
        for b, y in patterns[support]:
            if b.bit_count() != 3:
                continue
            for i in horizontal:
                if not (b >> i) & 1:
                    continue
                q = v ^ b ^ sum((1 << j) for j, d in zip(vertical, y) if d)
                assert q in C
                # Four witnesses at p. All are verified as actual lifted sites.
                witnesses = set()
                for w in adj[q]:
                    if w & ~mask & (b ^ (1 << i)) != (b ^ (1 << i)):
                        continue
                    axes = [j for j in vertical if (w >> j) & 1]
                    if len(axes) not in (1, 2) or any(y[vertical.index(j)] for j in axes):
                        continue
                    for z in product([-1, 1], repeat=len(axes)):
                        added = dict(zip(axes, z))
                        end = tuple(e + added.get(j, 0) for e, j in zip(y, vertical))
                        other = (v ^ q ^ w) & ~mask
                        assert q ^ w in C and other & (1 << i)
                        assert other.bit_count() in (1, 2)
                        assert other.bit_count() + sum(e * e for e in end) == 4
                        assert sum(e * f for e, f in zip(end, y)) == 1
                        witnesses.add((other, end))
                assert len(witnesses) == 4


def check(N, C):
    assert len(C) == 2 ** (N - 1) // N and all(w.bit_count() % 2 == 0 for w in C)
    adj = {w: supports(C, w) for w in C}
    spheres = Counter(w ^ (1 << i) for w in C for i in range(N))
    assert len(spheres) == 2 ** (N - 1) and set(spheres.values()) == {1}
    systems = set(adj.values())
    for S in systems:
        for T in choose(range(N), 3):
            check_six(N, S, sum(1 << j for j in T))
    print("length", N, "systems", len(systems), "free-coordinate choices", comb(N, 3))
    mask = (1 << (N - 1)) | (1 << (N - 2)) | (1 << (N - 3))
    # Check slice determination by the opposite-parity rule.
    for i in range(N):
        b = 1 << i
        for sign in [0, b]:
            face = {w for w in C if (w & b) == sign}
            assert len(face) == len(C) // 2
            outside = {t for t in spheres if (t & b) == sign}
            patched = outside - {w ^ (1 << j) for w in face for j in range(N) if i != j}
            assert face | {u ^ b for u in patched} == C
    verify_vectors(N, C, adj, mask)
    print("slice propagation and perpendicular witnesses pass")


if __name__ == "__main__":
    assert __debug__
    algebra()
    check(8, code(8))
    check(16, code(16))
    check(16, switched(code(16)))
    print("PASS")
