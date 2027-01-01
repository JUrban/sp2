"""Zonal matrices on unordered pairs, by Casimir descent on 2 by 2 matrices.

Rational polynomials. Variables a,b,c,d are the
entries of the cross Gram matrix in sum/difference orthonormal frames.
"""

from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from math import comb


def clean(x):
    return {m: v for m, v in x.items() if v}


def add(x, y, t=1):
    r = defaultdict(int, x)
    for k, v in y.items():
        r[k] += t * v
    return clean(r)


def lap(x):
    r = defaultdict(int)
    for m, c in x.items():
        for j, k in enumerate(m):
            if k >= 2:
                p = list(m)
                p[j] -= 2
                r[tuple(p)] += k * (k - 1) * c
    return clean(r)


def DD(x):
    """det(X) det(d/dX) x"""
    r = defaultdict(int)
    for (a, b, c, d), v in x.items():
        r[a, b, c, d] += v * (a * d + b * c)
        if a * d:
            r[a - 1, b + 1, c + 1, d - 1] -= v * a * d
        if b * c:
            r[a + 1, b - 1, c - 1, d + 1] -= v * b * c
    return clean(r)


def leading(p, q, i, j):
    # coefficient of z^i w^j in
    # (a+zc+wb+zwd)^(p-q) (ad-bc)^q
    h = p - q
    r = defaultdict(int)
    for u in range(max(0, i + j - h), min(i, j) + 1):
        m = comb(h, i) * comb(i, u) * comb(h - i, j - u)
        for k in range(q + 1):
            r[h - i - j + u + q - k, j - u + k, i - u + k, u + q - k] += (-1) ** k * comb(q, k) * m
    return clean(r)


def descend(x, p, q, n=16):
    l = p * (p + n - 2) + q * (q + n - 4)
    poly = dict(x)
    for h in range(p + q - 2, -1, -2):
        v = lap(x)
        if not v:
            break
        # Invert l-h(h+n-2)+2DD by Newton interpolation on its spectrum.
        x = {}
        for j in range(max(h - p, 0), h // 2 + 1):
            d = j * (h + 1 - j)
            g = l - h * (h + n - 2) + 2 * d
            assert g > 0
            x = add(x, v, Q(-1, g))
            v = {
                k: -2 * y / g if isinstance(y, Q) else Q(-2 * y, g)
                for k, y in add(DD(v), v, -d).items()
            }
            if not v:
                break
        assert not v
        poly.update(x)
    return poly


def indices(p, q):
    return list(range(q % 2, p - q + 1, 2))


@lru_cache(maxsize=None)
def exact(p, q):
    J = indices(p, q)
    z = [[] for _ in J]
    for ii, i in enumerate(J):
        for jj, j in enumerate(J):
            z[ii].append(descend(leading(p, q, i, j), p, q))
    return z
