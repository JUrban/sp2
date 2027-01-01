"""Zonal matrices on unordered pairs, by Casimir descent on 2 by 2 matrices.

Rational polynomials, numerical evaluation. Variables a,b,c,d are the
entries of the cross Gram matrix in sum/difference orthonormal frames.
"""

from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from math import comb
import numpy as np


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


@lru_cache(maxsize=None)
def coefficients(p, q):
    z = exact(p, q)
    m = len(z)
    powers = sorted({u for row in z for f in row for u in f})
    R = np.array([[[float(f.get(t, 0)) for t in powers] for f in row] for row in z])
    I = np.array([b == c == 0 for a, b, c, d in powers], float)
    A = R @ I
    L = np.linalg.inv(np.linalg.cholesky(A))
    R = np.einsum("ab,bck,dc->kad", L, R, L, optimize=True)
    return np.array(powers), R


def evaluate(X, p, q):
    powers, R = coefficients(p, q)
    deg = p + q
    t = np.ones((4, deg + 1, X.shape[1]))
    for j in range(1, deg + 1):
        t[:, j] = X * t[:, j - 1]
    y = np.ones((len(powers), X.shape[1]))
    for i in range(4):
        y *= t[i, powers[:, i]]
    return (y.T @ R.reshape((len(powers), -1))).reshape((-1, R.shape[1], R.shape[2]))


def kernels(X, what):
    if ":" in what:
        L = [tuple(map(int, y.split(":"))) for y in what.split(",")]
    else:
        L = [(s - q, q) for s in range(1, int(what) + 1) for q in range(s // 2 + 1)]
    for p, q in L:
        if indices(p, q):
            yield p, q, evaluate(X, p, q)
