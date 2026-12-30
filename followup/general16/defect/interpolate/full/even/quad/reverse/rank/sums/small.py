"""Exact enumeration in affine dimensions two to four. No external dependencies."""

from itertools import product, combinations, permutations
from fractions import Fraction as Q
from collections import defaultdict, Counter
from math import isqrt

D = range(4, 15, 2)


def first():
    E = list(combinations(range(4), 2))
    P = [[E.index(tuple(sorted((p[i], p[j])))) for i, j in E] for p in permutations(range(4))]
    for L in product(D, repeat=6):
        if any(tuple(L[i] for i in p) < L for p in P):
            continue
        a, b, c, f, g, h = L
        d = (a + b - f) // 2
        e = (a + c - g) // 2
        l = (b + c - h) // 2
        A = b * c - l * l
        B = a * c - e * e
        C = a * b - d * d
        D1 = e * l - c * d
        E1 = d * l - b * e
        L1 = d * e - a * l
        s = a * A + d * D1 + e * E1
        if C > 0 and s > 0:
            x = a // 2
            y = b // 2
            z = c // 2
            p = A * x + D1 * y + E1 * z
            q = D1 * x + B * y + L1 * z
            r = E1 * x + L1 * y + C * z
            u = p * x + q * y + r * z
            if u * 16 <= 63 * s:
                yield L, s, u, (A, B, C, D1, E1, L1), (p, q, r)


def heights(L, s, u, J, O):
    a, b, c, *_ = L
    A, B, C, D1, E1, L1 = J
    p, q, r = O
    F = defaultdict(list)
    basis = []
    for k, v, w, y in product(D, repeat=4):
        i = (k + a - v) // 2
        j = (k + b - w) // 2
        l = (k + c - y) // 2
        x = A * i + D1 * j + E1 * l
        y = D1 * i + B * j + L1 * l
        z = E1 * i + L1 * j + C * l
        h = s * k - x * i - y * j - z * l
        if h < 0:
            continue
        t = s * (k // 2) - p * i - q * j - r * l
        T = (i, j, l, x, y, z, k, h, t, 1)
        if not h:
            if not t:
                basis.append(T)
        elif 16 * t * t <= (63 * s - 16 * u) * h:
            F[Q(t * t, h)].append(T)
            if not t:
                F[0].append(T[:-1] + (-1,))
    return F, basis


def compatible(v, w, g, s):
    i, j, l, _, _, _, a, h, t, z = v
    _, _, _, x, y, r, b, H, T, Z = w
    x = s * (a + b) // 2 - i * x - j * y - l * r
    if t and T:
        x -= Q(t * T, g)
    elif h and H:
        u = isqrt(h * H)
        if u * u != h * H:
            return False
        x -= u * z * Z
    return 2 * s <= x <= 7 * s and x % s == 0


def maxclique(v, g, s):
    n = len(v)
    E = []
    for i, p in enumerate(v):
        E.append(sum(1 << j for j in range(i + 1, n) if compatible(p, v[j], g, s)))
    best = 0

    def expand(mask, k):
        nonlocal best
        best = max(best, k)
        while mask.bit_count() + k > best:
            x = mask & -mask
            mask -= x
            expand(mask & E[x.bit_length() - 1], k + 1)

    expand((1 << n) - 1, 0)
    return best


def triangles():
    cases = Counter()
    for a, b, c in product(D, repeat=3):
        if not a <= b <= c:
            continue
        t = (a + b - c) // 2
        s = a * b - t * t
        if s <= 0:
            continue
        p = (b * a - t * b) // 2
        q = (a * b - t * a) // 2
        h = 4 - Q(a * p + b * q, 2 * s)
        if h < Q(1, 16):
            continue
        Y = []
        for k, v, w in product(D, repeat=3):
            i = (k + a - v) // 2
            j = (k + b - w) // 2
            x = b * i - t * j
            y = a * j - t * i
            if x * i + y * j == s * k and 2 * (p * i + q * j) == s * k:
                Y.append((i, j, 0, x, y, 0, k, 0, 0, 1))
        count = 3 + maxclique(Y, Q(0), s)
        assert count <= 4 and (count < 4 or h in (Q(1, 2), 1, Q(3, 2), 2))
        cases[count] += 1
    print("Triangles", sorted(cases.items()))


def main():
    assert __debug__
    triangles()
    dist3 = Counter()
    dist4 = Counter()
    total = quick = 0
    high = defaultdict(set)
    for L, s, u, J, O in first():
        rows, B = heights(L, s, u, J, O)
        r = 4 - Q(u, s)
        k = 4 + maxclique(B, Q(0), s)
        assert k <= 8
        if k >= 7:
            assert r in [Q(2, 5), Q(1, 2), 1]
        if k >= 8:
            assert r in [Q(1, 2), 1]
        if k >= 5:
            assert r <= 2
        dist3[k] += 1
        for g, V in rows.items():
            total += 1
            if len(V) + len(B) + 4 <= 9:
                quick += 1
                continue
            h = 4 - (u + Q(g)) / s
            k = 4 + maxclique(V + B, g, s)
            dist4[k] += 1
            if k >= 10:
                high[k].add(h)
            assert k <= 13
            if k == 13:
                assert h == Q(2, 5)
            if k >= 11:
                assert h <= 1
            if k >= 10:
                assert h <= Q(8, 5)
    print("Tetrahedra", sorted(dist3.items()))
    print("Fourth-coordinate cases", total, "of which", quick, "need no graph search")
    assert sum(dist4.values()) + quick == total
    print("Clique searches", sorted(dist4.items()))
    for k, levels in sorted(high.items()):
        print(k, "points at", len(levels), "squared offsets from", min(levels), "to", max(levels))
    print("PASS")


if __name__ == "__main__":
    main()
