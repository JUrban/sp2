"""Arithmetic audit of stars.tex. No optimization package or table of codes."""

from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from math import comb, isqrt


def zonal(d, coeff):
    # Multiply the current zonal series successively by the next linear factor.
    c = [F(1)]
    for root in coeff:
        new = [F(0)] * (len(c) + 1)
        for k, r in enumerate(c):
            new[k] -= r * root
            new[k + 1] += 4 * r * (k + d - 2) / (2 * k + d - 2)
            if k:
                new[k - 1] += 4 * r * k / (2 * k + d - 2)
        c = new
    return c


def bounds():
    for dim, roots, expected in [
        (16, [-40, -3, -2, -1, 0, 1, 2], 4320),
        (8, [-4, -2, -2, 0, 0, 2], 240),
    ]:
        c = zonal(dim, roots)
        assert all(r > 0 for r in c)
        ans = sum(c)
        if dim == 16:
            ans += sum((-1) ** i * r for i, r in enumerate(c))
        assert ans == expected * c[0]
        if dim == 16:
            assert c[0] == F(172, 3)
        print(f"Dimension {dim} coefficients", *(r / c[0] for r in c))
    assert 65535 - 2160 - 2160 * 1024 // 72 == 32655
    assert 2160 * 855 // 2 > 32655 * comb(8, 2)
    for q in (4, 6, 8):
        for d in [1] if q == 4 else [0] if q == 6 else range(31):
            n = {
                4: [1024, 280, 0, d],
                6: [1080, 378, 72, d],
                8: [1680 - 56 * d, 120 + 28 * d, 240 - 8 * d, d],
            }[q]
            assert [sum((i + 1) ** (2 * j) * x for i, x in enumerate(n)) for j in (1, 2, 3)] == [
                540 * q,
                360 * q * q,
                360 * q**3,
            ]
            if q == 8:
                assert n[0] + n[2] == 1920 - 64 * d
                assert ((n[0] + n[2]) % 512 == 0 and n[0] + n[2] > 0) == (d in (6, 14, 22))
    # Verify the spherical covering inequality.
    assert F(1, 6) - F(6, 5) * F(1, 6) + F(21, 100) * F(1, 4) - F(1, 100) > 0
    print("Line counts and covering test pass.")


def rational():
    # A and the other 15 entries are products against an orthogonal root frame.
    for q in (6, 8, 10, 12, 14):
        delta = F(3, 2) if q == 6 else F(1)
        assert F(3 * q, 5) > delta**2
        # A+x_i are in [2,q/2]. Enumerate their histograms. When 2A is not
        # integral, every A-x_i lies strictly between 0 and delta.
        for sig in combinations_with_replacement(range(2, q // 2 + 1), 15):
            linear = sum(sig)
            d = linear**2 - 16 * (sum(x * x for x in sig) - 2 * q)
            if d < 0 or isqrt(d) ** 2 != d:
                continue
            for sign in (-1, 1):
                a = F(linear + sign * isqrt(d), 16)
                if a <= delta or (2 * a).denominator == 1:
                    continue
                assert not all(0 <= x - a <= a and 0 < 2 * a - x < delta for x in sig)
        assert all((j * j * (j * j - 1) * (j * j - 4)) % 360 == 0 for j in range(q // 2 + 1))
        assert F(1, 4) * F(-3, 4) * F(-15, 4) / 360 == F(1, 512)
    print("All rational non-half-integral frame cases excluded.")


def mixed(a, q, p, i, j):
    # (b+u w)^(2m) gives the mixed power sums by polarization.
    m = (i + j) // 2
    assert i + j == 2 * m and 1 <= m <= 3
    c = [1]
    for _ in range(m):
        d = [0] * (len(c) + 2)
        for l, v in enumerate(c):
            for r, y in enumerate([a, 2 * p, q]):
                d[l + r] += v * y
        c = d
    return F((540 if m == 1 else 360) * c[j], comb(i + j, i))


def histograms(count, maximum, target, end):
    # Each nonnegative height t contributes (t^2, 4t^3-t).
    if target > count * maximum**2 or end > (4 * maximum) * target:
        return 0
    if maximum == 0:
        return int(target == 0 and end == 0)
    return sum(
        histograms(
            count - x, maximum - 1, target - x * maximum**2, end - x * (4 * maximum**3 - maximum)
        )
        for x in range(min(count, target // (maximum**2), end // (4 * maximum**3 - maximum)) + 1)
    )


def strips():
    cases = 0
    for q, a in product((6, 8, 10, 12, 14), (4, 8)):
        for p in range(a // 4 % 2, isqrt(a * q) + 1, 2):

            def moment(i, j):
                return mixed(a, q, p, i, j)

            for h in [0, 1] if a == 4 else [6, 14, 22]:
                m2 = (moment(4, 2) - 4 * moment(2, 2) - moment(4, 0) / 4 + moment(2, 0)) / 192 + F(
                    h, 4
                )
                end = (4 * moment(3, 3) - 16 * moment(1, 3) - moment(3, 1) + 4 * moment(1, 1)) / 48
                if a == 4:
                    assert m2 - h * p * p != 0
                    assert m2 - F(h, 4) == p * p - 4 * q + F(15, 4)
                else:
                    assert m2 == 4 * q - F(15, 2) + F(h, 4) + 7 * p * p
                    assert end == (24 * q - 15) * p + 12 * p**3
                    assert m2.denominator == end.denominator == 1
                    assert histograms(h, min(p, q // 2), int(m2), int(end)) == 0
                cases += 1
    for q in (6, 8, 10, 12):
        assert (4 * q + 106) ** 2 > 44 * (24 * q + 188)
        assert (4 * q + 110) ** 2 > 52 * (24 * q + 190)
        for p in (6, 8):
            for h in (6, 14, 22):
                assert (
                    16 * (4 * q + (h - 30) // 4 + 7 * p * p) ** 3
                    > h * ((24 * q - 15 + h) * p + 12 * p**3) ** 2
                )
    assert (F(37, 5) - 2) ** 2 < 4 * F(37, 5)
    for q, r in [(6, 10), (8, 12), (10, 16)]:
        assert (r + 4 - (q + 2)) ** 2 <= 4 * r
    print(f"Polarization and {cases} short-representative cases pass.")


def fourteen():
    # Keep every candidate under the inequalities in the text, independently
    # of the preceding full enumeration of histograms.
    out = []
    for p, h in product(range(0, 11, 2), (6, 14, 22)):
        m2 = 56 + (h - 30) // 4 + 7 * p * p
        for m1 in range(1 + h * min(p, 7)):
            m3 = F(321 * p + 12 * p**3 + m1, 4)
            if (m3 - m1) % 6 or m1 * m1 > h * m2 or m2 * m2 > m1 * m3 or m2**3 > h * m3 * m3:
                continue
            out.append((p, h, m1, m2, m3))
    assert out == [(2, 22, 38, 82, 194), (4, 22, 60, 166, 528), (6, 22, 82, 306, 1150)]
    polys = [[0, -2, 3, -1], [24, -26, 9, -1], [0, 12, -7, 1]]
    for (p, h, m1, m2, m3), coeff, value in zip(out, polys, [-24, -66, -8]):
        assert all(sum(c * z**i for i, c in enumerate(coeff)) >= 0 for z in range(p + 1))
        assert sum(c * x for c, x in zip(coeff, [h, m1, m2, m3])) == value
    print("Three residual height patterns at squared length 14 excluded.")


def four():
    c = F(1037, 1000)
    for d, cut in [(10, F(149, 20)), (F(149, 20), 6)]:
        assert (d + 4 - cut) ** 2 < 4 * c * c * d
    assert 4 < c * c * 6
    for a, limit in [(14, 0), (16, F(135, 4))]:
        assert 360 * (a**3 - 21 * a**2 + 126 * a - 384) > 2160 * limit
    w = [1]
    for j in range(1, 14, 2):
        w.append(F(comb(16, j) - (17 - j) * w[-1], j + 1))
    assert w == [1, 0, 140, 448, 870, 448, 140, 0] and sum(w) + 1 == 2048
    print("Radius four boundary inequalities and binary counts pass.")


def volume():
    """Verify the pattern lists and comparisons in Section 12."""

    def patterns(total, length, values):
        if not total:
            return {()} if not length or 0 in values else set()
        if total < 0 or not length or not values:
            return set()
        out = set()
        for i, k in enumerate(values):
            if k * k > total:
                continue
            for z in patterns(total - k * k, length - 1, values[i:]):
                out.add(((k,) if k else ()) + z)
        return out

    # In D16+ a center has no weight-two residue in the integral part.
    vals = patterns(10, 16, (3, 2, 1, 0))
    assert {u for u in vals if sum(v % 2 for v in u) != 2} == {(1,) * 10, (2,) + (1,) * 6}
    assert patterns(40, 16, (5, 3, 1)) == {(5,) + (1,) * 15, (3,) * 3 + (1,) * 13}
    # The maxima of the two piecewise linear estimates occur at endpoints
    # or intersections of the respective affine expressions.
    for lines in (((2, 6), (6, -2)), ((3, 4), (F(11, 2), -1))):
        (a, b), (c, d) = lines
        t = F(c - a, b - d)
        assert max(min(a + b * x, c + d * x) for x in (0, t, 1)) == 5
    assert patterns(6, 8, (2, 1, 0)) == {(2, 1, 1), (1,) * 6}
    assert patterns(24, 8, (3, 1)) == {(3, 3) + (1,) * 6}
    assert patterns(8, 7, (2, 1, 0)) == {(2, 2), (2, 1, 1, 1, 1)}
    assert patterns(3, 7, (1, 0)) == {(1, 1, 1)}
    assert 77 < 9**2
    # Volumes and mean squared radius.
    assert 1 + F(480, 32) == 16
    assert all(r**8 * (1 - F(16, 18) * r / 2) == w for r, w in [(1, F(5, 9)), (2, F(256, 9))])
    print("Volume weights and bisector arithmetic pass.")


def patch():
    c = F(1037, 1000)
    b = F(1, 8)
    value = 360 - 360 * (c * c + 2 * b) + 540 * (b * b + 2 * c * c * b) - 2160 * c * c * b * b
    assert value == F(18577125, 10**8) > 0
    r = F(386, 100)
    t = F(7, 8)
    assert c * r > 4 and r * r < (2 - t) ** 2 * 12
    assert (r * r - 16 * t) / (1 - t) + 12 * t < 18
    assert (F(37, 2) - r * r - (1 - t) ** 2 * 12) ** 2 > 4 * r * r * (1 - t) ** 2 * 12
    assert (48 - 24 - 4) ** 2 > 4 * 24 * 4
    a = F(37, 2)
    assert (a + 4 - 14) ** 2 < 4 * a
    print("Moving ball and directional tests pass.")


if __name__ == "__main__":
    bounds()
    rational()
    strips()
    fourteen()
    four()
    volume()
    patch()
