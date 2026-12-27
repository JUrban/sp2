"""Arithmetic for the character support lemma. Python 3 standard library."""

from fractions import Fraction as Q
import sys, json
from pathlib import Path
from math import isqrt

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
from angle_check import add, zonals
from bridge_check import affine, asints, negexp, PI, atan, mul, partition
from even_check import need, positive_ray, polynomials, evaluate

A = [Q(255, 11264), Q(85, 384), Q(323, 704)]
N = 2021
T = 424000
P = [row[::2] for row in zonals(16, 2)[::2]]


def expansion(b):
    # Zonals P_j(sqrt(t)/2). Coefficients in t^k, then collect powers of r.
    v = [[Q(0)] * 4 for _ in range(4)]
    for k, c in enumerate(b):
        row = [Q(0)] * k + [c]
        for j in range(k, -1, -1):
            v[j][k] = row[j] / P[j][-1]
            row = add((1, row), (-v[j][k], P[j]))
        need(not any(row))
    return v


def criterion(v, fac, l, r):
    t = [-T / fac]
    for i, b in enumerate(v):
        a = N**2 if i == 0 else -Q(T, 6000) / A[i - 1]
        t = add((1, t), (a, mul(b, b)))
    need(partition(v[0], l, r) > 0)
    # Prove a unit of strict slack.
    t[0] -= 1
    pieces = partition(t, l, r)
    print("Cauchy test", l, r, fac, pieces, "pieces")


def moments():
    q = Q(79, 25)
    b = [0, q, -q * Q(9, 10), q * Q(13, 80)]
    need(partition(add((1, [1]), (-1, b)), Q(0), Q(4)) > 0)
    criterion([[evaluate(p, 1)] for p in expansion(b)], Q(1), Q(0), Q(1))
    u = Q(224, 39)
    h = [0, u, -Q(9, 7) * u, Q(2, 7) * u]
    need([evaluate(h, Q(j * j, 4)) for j in range(4)] == [0, 1, 0, Q(-75, 13)])
    criterion(expansion(h), Q(3, 2), Q(13, 20), Q(19, 20))


def radial(d, r, lim):
    z = json.loads((here / f"index{d}.json").read_text())
    need(len(z) == 32 and all(type(i) is int for i in z))
    p, h = polynomials(z)
    cut = Q(493, 50) * r
    need(cut < PI**2 * r)
    a = positive_ray(affine(p, 16, 1))
    b = positive_ray(asints(affine([-t for t in h], cut, 1)))
    need(16 * atan(5, 7) - 4 * atan(239, 2) < Q(355, 113))
    t = 2 * evaluate(p, 16) * negexp(8)[0]
    need(t > 0 and h[0] > 0)
    v = (h[0] * Q(355, 226) ** 8 * Q(5, 79 * d) - p[0]) / t
    need(v < lim)
    print("Index", d, a, b, "line bound below", lim)
    if d == 3:
        # Same polynomial, covolume only 2*15.8, no deletions.
        need((h[0] * Q(355, 226) ** 8 * Q(5, 158) - p[0]) / t < N)
    need(N - isqrt(T if d == 3 else (2 * T) // 3) >= lim)


if __name__ == "__main__":
    moments()
    radial(2, Q(19, 20), 1479)
    radial(3, Q(13, 20), 1349)
    print("Support checks PASS")
