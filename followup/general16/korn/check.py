"""Small independent checks for korn.tex. Python standard library only."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def roots(n):
    # All entries doubled, even for the half-integral E8 roots.
    R = []
    for i, j in combinations(range(n), 2):
        for a, b in product((-2, 2), repeat=2):
            z = [0] * n
            z[i], z[j] = a, b
            R.append(tuple(z))
    if n == 8:
        R += [s for s in product((-1, 1), repeat=8) if sum(s) % 4 == 0]
    assert len(R) == 30 * n
    assert all(dot(x, x) == 8 for x in R)
    return R


def marks():
    for n in (8, 16):
        R = roots(n)
        m = Counter(tuple(a + b for a, b in zip(x, y)) for x in R for y in R if not dot(x, y))
        counts = Counter(m.values())
        print("Orthogonal root sums", n, sorted(counts.items()))
        assert all(dot(v, v) == 16 for v in m)
        if n == 16:
            assert counts == {30: 32, 6: 29120}
            assert 32 + (480 * 30 - 32 * 30) // 6 + 2048 == 4320
        else:
            assert counts == {14: 2160}
            assert 480 * 14 // 14 + 480 * 16 // 2 == 4320


def zonal():
    for t in range(-4, 5):
        row = [Q(1), Q(t, 4)]
        for j in range(1, 6):
            row.append(((2 * j + 14) * row[1] * row[j] - j * row[j - 1]) / (j + 14))
        poly = t * t * (t * t - 1) * (t * t - 4)
        assert dot(row[::2], [Q(4, 3), Q(1020, 11), Q(2720, 3), Q(20672, 11)]) == poly
    assert 2 * poly == 4320 * Q(4, 3)
    v = Q(1)
    for k in range(3):
        v *= Q(4 * (2 * k + 1), 16 + 2 * k)
        if k:
            assert v == Q(1, 6)
    print("Zonal polynomial at nine arguments and projection moments OK")


def local():
    rng = Random(737)
    for _ in range(12):
        # Work with e_i in place of r_i, correcting Q_z by a factor two.
        b, c = [[[rng.randrange(-9, 10) for _ in range(16)] for _ in range(16)] for _ in range(2)]
        D = Qz = 0
        for i, j in combinations(range(16), 2):
            for s, t in product((-1, 1), repeat=2):
                w = [b[i][k] + s * c[i][k] - b[j][k] - t * c[j][k] for k in range(16)]
                D += dot(w, w)
                Qz += 2 * (s * w[i] - t * w[j]) ** 2
        means = [Q(sum(row), 16) for row in zip(*b)]
        H = sum(dot(z, z) for z in b) - 16 * dot(means, means)
        C2 = sum(dot(z, z) for z in c)
        assert D == 4 * (16 * H + 15 * C2)
        sym2 = sum(Q(c[i][j] + c[j][i], 2) ** 2 for i, j in product(range(16), repeat=2))
        trace = sum(c[i][i] for i in range(16))
        extra = 16 * sum((b[i][i] - means[i]) ** 2 for i in range(16))
        extra += trace**2 + 12 * sum(c[i][i] ** 2 for i in range(16))
        assert Qz == 8 * (H + 2 * sym2 + extra)
    print("Vacancy identities on twelve integer fields OK")


def constants():
    for d in [Q(1, 8), Q(1, 10)]:
        a = 2 * d - d * d / 2
        assert d * d / 4 + a / 2 == d and (4 - d) * d == 2 * a
        assert 2 * d * d < Q(1, 25)
        if d == Q(1, 8):
            assert (Q(4, 15) - d) / a == Q(272, 465) > Q(7, 12)
        else:
            assert (Q(4, 15) - d - Q(17, 4) * d * d) / a == Q(149, 234) > Q(7, 12)
            assert 4 * (Q(1, 8) - d - Q(7, 4) * d * d) / a == Q(2, 13)
    for r in range(5):
        assert 18 * r * r + 8 - (2 + r) ** 2 * (r * r + 1) == (2 - r) * (r**3 + 6 * r * r - r + 2)
    print("Endpoint bounds, determinant coefficients and quartic identity OK")


if __name__ == "__main__":
    assert __debug__
    marks()
    zonal()
    local()
    constants()
