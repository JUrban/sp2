"""Exact Fourier LP matching witnesses. Run with Python 3 and assertions enabled."""

from fractions import Fraction
from itertools import product, combinations_with_replacement
from collections import defaultdict
from functools import lru_cache
import json
from pathlib import Path


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def e_matrix():
    # Simple roots. Center 0 has arms of lengths 1, 2, 4.
    edges = [(0, 1), (0, 2), (2, 3), (0, 4), (4, 5), (5, 6), (6, 7)]
    nbr = [[] for i in range(8)]
    for i, j in edges:
        nbr[i].append(j)
        nbr[j].append(i)

    def row(x):
        return [2 * x[i] - sum(x[j] for j in js) for i, js in enumerate(nbr)]

    seen = set()
    orbits = []
    for z in range(4**8):
        x = tuple((z >> (2 * j)) % 4 for j in range(8))
        if x in seen:
            continue
        queue = [x]
        seen.add(x)
        for y in queue:
            for i, a in enumerate(row(y)):
                v = y[:i] + ((y[i] - a) % 4,) + y[i + 1 :]
                if v not in seen:
                    queue.append(v)
                    seen.add(v)
        orbits.append(queue)
    assert len(orbits) == 10
    q = []
    matrix = []
    for C in orbits:
        x = C[0]
        b = row(x)
        q.append(dot(b, x) // 2)
        matrix.append([sum((1, 0, -1, 0)[dot(b, y) % 4] for y in D) for D in orbits])
    assert [sum(len(o) for o, a in zip(orbits, q) if a == i) for i in range(4)] == [
        1,
        240,
        2160,
        6720,
    ]
    ij = list(combinations_with_replacement(range(len(q)), 2))
    F = [
        [matrix[i][a] * matrix[j][b] + (a != b) * matrix[i][b] * matrix[j][a] for a, b in ij]
        for i, j in ij
    ]
    return F, [q[i] + q[j] for i, j in ij]


# Type D. A state records the half bit s, the residue histogram h,
# and the aggregate carry bit t before identifying by the all-twos vector.
def hist():
    for a in range(17):
        for b in range(17 - a):
            for c in range(17 - a - b):
                d = 16 - a - b - c
                if (b + d) % 2 == 0:
                    yield (a, b, c, d)


def flip(z):
    s, h, t = z
    yield (s, h[2:] + h[:2], (t + h[2] + h[3]) % 2)
    for i, j in combinations_with_replacement(range(4), 2):
        if not h[i] or h[j] <= (i == j):
            continue
        ht = list(h)
        p = t
        for v in i, j:
            ht[v] -= 1
            ht[(-v - s) % 4] += 1
            if v + s > 0:
                p ^= 1
        yield s, tuple(ht), p


def orbit():
    states = set()
    ls = []
    for s, h, t in product(range(2), list(hist()), range(2)):
        if (s, h, t) in states:
            continue
        a = [(s, h, t)]
        states.add(a[0])
        for z in a:
            for zz in flip(z):
                if zz not in states:
                    a.append(zz)
                    states.add(zz)
        ls.append(sorted(a))
    return ls


def norm(z):
    s, h, t = z
    vals = [2 * i + s for i in range(4) for _ in range(h[i])]
    rs = [(u + 4) % 8 - 4 for u in vals]
    cor = (t + sum((x - y) // 8 for x, y in zip(vals, rs))) % 2
    n = sum(u * u for u in rs) + cor * min(64 - 16 * abs(u) for u in rs)
    assert n % 8 == 0
    return n // 8


@lru_cache(None)
def char(h):
    D = {(0, 0, 0, 0, 0): 1}
    for i in range(4):
        for _ in range(h[i]):
            N = defaultdict(int)
            for k, v in D.items():
                for j in range(4):
                    z = list(k)
                    z[j] += 1
                    z[4] = (z[4] + i * j) % 4
                    N[tuple(z)] += v
            D = N
    return D


def row(z, ls):
    s, h, t = z
    cnt = char(h)
    a = sum(i * v for i, v in enumerate(h)) // 2

    def val(r):
        y, n, u = r
        b = sum(i * v for i, v in enumerate(n)) // 2
        k = (s * b + y * a + 2 * (s * u + y * t)) % 4
        return cnt[n + ((-k) % 4,)] - cnt[n + ((2 - k) % 4,)]

    ans = [sum(val(r) for r in C) for C in ls]
    assert all(x % 2 == 0 for x in ans)
    return [x // 2 for x in ans]


def d_matrix():
    classes = sorted(orbit(), key=lambda z: min(map(norm, z)))
    minima = [min(map(norm, z)) for z in classes]
    for i, z in enumerate(classes):
        assert all(norm(r) % 4 == minima[i] % 4 for r in z)
    return [row(z[0], classes) for z in classes], minima


def verify(label, F, m, records):
    n = len(F)
    assert sum(F[0]) == 2**32 and F[0][0] == 1 and min(F[0]) > 0
    assert [sum(F[0][j] for j in range(n) if m[j] == i) for i in range(4)] == [
        1,
        480,
        61920,
        1050240,
    ]
    for i, line in enumerate(F):
        for j, c in enumerate(zip(*F)):
            assert F[0][i] * F[i][j] == F[0][j] * F[j][i]
            assert dot(line, c) == (1 << 32) * (i == j)

    def read(name):
        d = records[label][name]
        assert all(0 <= int(i) < n and type(a) is int for i, a in d.items())
        return [d.get(str(i), 0) for i in range(n)]

    f = read("test")
    p = read("measure_transform")
    assert f[0] > 0 and p[0] > 0
    ft = [dot(line, f) for line in F]
    a = [dot(line, p) for line in F]
    assert min(ft) >= 0 and min(a) >= 0 and min(p) >= 0
    assert a[0] > 0 and ft[0] > 0
    for i in range(1, n):
        if m[i] < 4:
            assert a[i] == 0
        else:
            assert f[i] <= 0
    upper = Fraction(2**32 * f[0], ft[0])
    feasible = Fraction(dot(F[0], a), a[0])
    assert upper == feasible
    print(label, n, "orbits")
    print("pair LP", upper, "relative to target", upper / 2**20)


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("pairs.json").read_text())
    for name, builder in [("E", e_matrix), ("D", d_matrix)]:
        verify(name, *builder(), data)
