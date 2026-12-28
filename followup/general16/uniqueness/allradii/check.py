"""Exact certificate for a uniform obstruction to the CDLS three-point bound in R^16.

Run python check.py. Standard library only, no optimization. See allradii.pdf.
"""

import itertools
import sys
from fractions import Fraction as Q
from math import comb, factorial, isqrt, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
M, N = 8250, 270000
RADII = (Q(2), Q(13, 5))


def atan_partial(a, n):
    return sum(Q((-1) ** k, (2 * k + 1) * a ** (2 * k + 1)) for k in range(n))


def volume():
    # Machin's identity, 4 atan(1/5) - atan(1/239) = pi/4
    lo = 16 * atan_partial(5, 20) - 4 * atan_partial(239, 21)
    hi = 16 * atan_partial(5, 21) - 4 * atan_partial(239, 20)
    v = Q("0.235330630358893204")
    assert 0 < lo < hi and lo**8 / factorial(8) > v
    assert hi**8 / factorial(8) < v + Q(1, 10**18)
    return v, v + Q(1, 10**18)


def upper_sqrt(q):
    assert q >= 0
    return Q(1 + isqrt((q.numerator * 10**40) // q.denominator), 10**20)


def angular(L):
    # The three pairs are in the order (1,1), (1,2), (2,2).
    limits = (Q(1, 2), Q(13, 20), Q(119, 169))
    weights = (M * (M - 1), M * N, N * (N - 1))
    H = [[Q(0)] * 3 for _ in range(L + 1)]
    tail = [Q(0)] * 3
    lines = (HERE / "angles.txt").read_text().splitlines()
    for line in lines:
        index, point, part = line.split()
        i, t, a = int(index), Q(point), Q(int(part), 10**9)
        assert i in (0, 1, 2) and -1 < t <= limits[i] and a >= 0
        z = [Q(1), t]
        for j in range(1, L + 1):
            z.append(((2 * j + 14) * t * z[j] - j * z[j - 1]) / (j + 14))
        w = weights[i] * a
        for j in range(L + 1):
            H[j][i] += w * z[j]
        b = z[L] ** 2 + (z[L + 1] - t * z[L]) ** 2 / (1 - t * t)
        tail[i] += w * upper_sqrt(b)
    assert tuple(H[0]) == weights
    for j in range(1, L + 1):
        a, b, d = H[j]
        assert M + a > 0 and (M + a) * (N + d) > b * b, j
    a, b, d = tail
    assert M - a > 0 and (M - a) * (N - d) > b * b
    print(
        len(lines),
        "angular masses. Moment matrices pass through degree",
        L,
        "and on the infinite tail.",
    )


def profile():
    vlo, vhi = volume()
    lines = (HERE / "levels.txt").read_text().splitlines()
    p = Q(lines[0])
    assert 0 < p < 1
    terms = [(p * M, 8, RADII[0]), (p * N, 8, RADII[1])]
    b, r = Q(0), Q(0)
    for line in lines[1:]:
        idx, amt = map(int, line.split())
        x = Q(idx, 40)
        level = Q(amt, 10**16)
        assert x > r and x >= 2
        cap = vlo * Q(17, 160) * (1 - p if x < RADII[1] + 2 else 1)
        assert 0 <= level <= cap
        # A jump level-b of Vh gives a signed ball in h - h(infinity).
        terms.append(((b - level) * x**16, 9, x))
        b, r = level, x
    assert b > Q(8, 125) * vhi
    print(len(lines) - 1, "step radii. Tail density exceeds 8/125.")
    return terms


def lower(terms, T, D, eps):
    """Polynomial lower bound on G(T sqrt(u)) - eps on 0 <= u <= 1."""
    assert T > 0 and D >= 2 and D % 2 == 0
    a = [Q(1) - eps] + [Q(0)] * D
    outer = Q(0)
    for w, m, r in terms:
        outer += abs(w) * factorial(m - 1) * (2 / (T * r)) ** (m - 1)
        z = (r * T / 2) ** 2
        assert z < D * (D - 1 + m)
        a[0] += w
        # End on the last negative term in each signed expansion.
        jmax = D if w <= 0 else D - 1
        for j in range(1, jmax + 1):
            w = -w * z / (j * (j - 1 + m))
            a[j] += w
    assert outer < 1 - eps
    print("Bessel tail beyond", T, "passes. Polynomial degree", D)
    return a


def bernstein(a):
    d = len(a) - 1
    b = [v / comb(d, i) for i, v in enumerate(a)]
    scale = lcm(*(v.denominator for v in b))
    c = [int(x * scale) for x in b]
    return [sum(comb(j, i) * c[i] for i in range(j + 1)) for j in range(d + 1)]


def check_positive(b, depth=0):
    """Integer de Casteljau halving. On success return leaf count and maximum depth."""
    if min(b) > 0:
        return 1, depth
    assert depth < 32 and b[0] > 0 and b[-1] > 0, depth
    left, right = [], []
    while b:
        left.append(b[0] << (len(b) - 1))
        right.append(b[-1] << (len(b) - 1))
        b = [x + y for x, y in itertools.pairwise(b)]
    n1, d1 = check_positive(left, depth + 1)
    n2, d2 = check_positive(right[::-1], depth + 1)
    return n1 + n2, max(d1, d2)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run without -O. This verifier uses assertions.")
    angular(50)
    eps = Q(1, 1000)
    coeffs = lower(profile(), 38, 332, eps)
    n, d = check_positive(bernstein(coeffs))
    print("Bernstein positivity on", n, "intervals. Maximum depth", d)
    print("PASS. Continuous Fourier part exceeds", eps, "everywhere.")
