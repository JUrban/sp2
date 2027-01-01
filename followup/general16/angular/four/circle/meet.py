"""Bounds for low transverse degrees at opposite ends of one edge.
The trigonometric phase divided by its reversal has distance from one
at least sqrt(3). All valences and norms here are integers or rational.
"""

from functools import lru_cache as memo
from fractions import Fraction as F
from math import comb, factorial, prod, isqrt
import sys


def fall(L, j):
    return prod(range(L - j + 1, L + 1))


@memo(None)
def terms(a, j):
    return [
        (-1) ** k * comb(j, k) * fall(j + 2 * a + k, k) * fall(a + j, j - k) for k in range(j + 1)
    ]


def polynomial(a, j, L):
    return [u * fall(L - k, j - k) for k, u in enumerate(terms(a, j))]


def value(poly, i):
    v = poly[-1]
    for k in range(len(poly) - 2, -1, -1):
        v = v * (i - k) + poly[k]
    return v


def weight(a, L, i):
    return comb(i + a, a) * comb(L - i + a, a)


def square(a, j, L):
    n = F(fall(a + j, j) ** 2 * factorial(j), (2 * a + 2 * j + 1) * factorial(j + 2 * a))
    n *= prod(range(L - j + 1, L + 2 * a + 2 + j))
    assert n.denominator == 1
    return n.numerator


def basis(a, s, L, u):
    return [
        [value(poly, i) for i in range(u + 1)]
        for poly in (polynomial(a, j, L) for j in range(s + 1))
    ]


def verify(a, s):
    for L in range(2 * a + 2 * s + 2):
        Q = basis(a, s, L, L)
        w = [weight(a, L, i) for i in range(L + 1)]
        for j in range(s + 1):
            assert [v * (-1) ** j for v in Q[j]] == Q[j][::-1]
            for k in range(j + 1):
                assert sum(x * y * z for x, y, z in zip(Q[j], Q[k], w)) == (
                    square(a, j, L) if j == k else 0
                )


def differences(V):
    while V:
        yield V[0]
        V = [v - u for u, v in zip(V, V[1:])]


def envelope(a, s, L):
    # For L' >= L integral. Evaluate the coefficients of the discrete
    # antiderivative at i=-a for the first a+j+k+1 choices of L'.
    b = a + 2 * s
    assert L >= b
    T = [[[] for k in range(j + 1)] for j in range(s + 1)]
    for v in range(b + 1):
        M = L + v
        Q = basis(a, s, M, b)
        w = [weight(a, M, i) for i in range(b + 1)]
        for j in range(s + 1):
            for k in range(j + 1):
                d = a + j + k
                if v <= d:
                    f = [0] * a + [w[i] * Q[j][i] * Q[k][i] for i in range(d + 1)]
                    T[j][k].append(list(differences(f))[a:])
    P = [[0] * (s + 1) for j in range(s + 1)]
    for j in range(s + 1):
        for k in range(j + 1):
            # Denominator grows at least as (1+v/Z)^D
            D = 2 * a + 1 + j + k
            Z = L + 2 * a + 1 + j
            n = 0
            for m, vals in enumerate(zip(*T[j][k]), a):
                B = max(
                    (abs(x) * Z**i + fall(D, i) - 1) // fall(D, i)
                    for i, x in enumerate(differences(list(vals)))
                )
                n += (2 * B << 64) // isqrt(3 ** (m + 1) << 128) + 1
            r = 1000000000
            p = F(n * r // isqrt(square(a, j, L) * square(a, k, L)) + 1, r)
            P[j][k] = P[k][j] = min(p, F(1))
    return P


def simple(P, h):
    return min(1.0, sum(float(x) ** 2 for v in P[:h] for x in v[:h]) ** 0.5) if h > 0 else 0.0


def report(P, q):
    # Two low ranges. Above degree twelve budget .047.
    a, b = simple(P, 7 - q), simple(P, 13 - q)
    print(q, round(a, 7), round(b, 7), round(0.023 - 0.6 * a - 0.283 * b, 6), flush=True)


if __name__ == "__main__":
    H = int(sys.argv[1])
    q = int(sys.argv[2])
    s = H - q
    a = q + 6
    verify(a, s)
    for p in map(int, sys.argv[3:]):
        P = envelope(a, s, p - q)
        print("p >=", p, end=" ")
        report(P, q)
