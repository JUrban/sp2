"""All-frequency sign for profile.txt using only Python integers and fractions."""

from fractions import Fraction as Q
from math import comb, factorial, lcm, isqrt
from pathlib import Path
from itertools import pairwise


def rows():
    raw = (Path(__file__).with_name("profile.txt")).read_text().splitlines()
    R, d = map(Q, raw[0].split())
    assert R == Q(13, 2) and d == Q(299, 20000)
    assert Q(1016, 1000) * Q(31416, 10000) ** 8 < 16 * factorial(8) * d
    terms = [(Q(4), 8, Q(4320)), (Q(16, 3), 8, Q(4096)), (R * R, 9, -d * R**16)]
    prev = Q(6)
    for line in raw[1:]:
        s, w = map(Q, line.split())
        assert prev < s < R * R and w > 0
        prev = s
        terms.append((s, 8, w))
    print("Exterior spheres", len(raw) - 1)
    return terms


def lower(terms, T, D, slack):
    coeff = [1 - slack] + [Q(0)] * D
    cost = Q()
    assert D % 2 == 0
    for s, m, w in terms:
        a = Q(isqrt((s.numerator * 10**10) // s.denominator), 10**5)
        assert 0 < a and a * a <= s
        cost += abs(w) * factorial(m - 1) * (2 / (T * a)) ** (m - 1)
        z = s * T * T / 4
        assert D * (m + D - 1) > z
        coeff[0] += w
        for j in range(1, D + int(w < 0)):
            w *= -z / (j * (m + j - 1))
            coeff[j] += w
    assert cost + slack < 1
    print("Bessel tail beyond", T, "cost below", 1 - slack, "degree", D)
    return coeff


def bernstein(a):
    d = len(a) - 1
    v = [x / comb(d, i) for i, x in enumerate(a)]
    scale = lcm(*(x.denominator for x in v))
    c = [x.numerator * (scale // x.denominator) for x in v]
    row = [1]
    out = []
    for i in range(d + 1):
        out.append(sum(b * h for b, h in zip(c, row)))
        row = [1] + [x + y for x, y in pairwise(row)] + [1]
    return out


def cover(b, depth=0):
    if min(b) > 0:
        return 1, depth
    assert depth < 32 and min(b[0], b[-1]) > 0, depth
    left, right = [], []
    while b:
        j = len(b) - 1
        left.append(b[0] << j)
        right.append(b[-1] << j)
        b = [a + c for a, c in pairwise(b)]
    k, g = cover(left, depth + 1)
    m, h = cover(right[::-1], depth + 1)
    return k + m, max(g, h)


if __name__ == "__main__":
    assert __debug__
    slack = Q(1, 200)
    coeff = lower(rows(), 49, 482, slack)
    cnt, dep = cover(bernstein(coeff))
    print("Positive lower controls", cnt, "intervals, maximum depth", dep)
    print("Continuous Fourier remainder exceeds", slack)
