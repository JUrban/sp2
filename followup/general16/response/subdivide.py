"""Half-line, interval and cube sign tests from radial and angular/soft/full."""

from flint import fmpq as Q, fmpq_poly as P
from math import comb, lcm
import numpy as np

x = P([0, 1])


def need(ok):
    if not ok:
        raise ArithmeticError("test failed")


def ray(p, depth=0):
    a = p.numer().coeffs()
    need(a and a[0] >= 0 and a[-1] > 0 and depth < 100)
    if min(a) >= 0:
        return 1
    # Map via t=1+2x or via t=1/(1+2x) with denominators cleared.
    b = P(p.coeffs()[::-1])
    return ray(p(1 + 2 * x), depth + 1) + ray(b(1 + 2 * x), depth + 1)


def segment(p, l, u):
    need(l < u and p(l) > 0 and p(u) > 0)
    # First map to [0,1], then put the new variable equal to 1/(1+x).
    b = p(l + (u - l) * x)
    return ray(P(b.coeffs()[::-1])(1 + x))


def expand(z, odd=False):
    a, b, p = P([]), P([1]), P([])
    for j, w in enumerate(z):
        p += (-w if odd and j % 2 else w) * b
        a, b = b, ((2 * j + 8 - x) * b - j * a) / (j + 8)
    return p


def integral(A):
    d = lcm(*(int(y.denominator) for y in A.flat))
    return np.array(
        [int(y.numerator) * (d // int(y.denominator)) for y in A.flat], dtype=object
    ).reshape(A.shape)


def matrix(n, a, b):
    # monomials at a+(b-a)*t in the normalized Bernstein basis
    Z = np.zeros((n + 1, n + 1), dtype=object)
    for k in range(n + 1):
        for i in range(n + 1):
            Z[i, k] = sum(
                Q(comb(k, j) * comb(i, j), comb(n, j)) * a ** (k - j) * (b - a) ** j
                for j in range(min(i, k) + 1)
            )
    return integral(Z)


def apply(A, M, i):
    B = np.moveaxis(A, i, 0)
    return np.moveaxis((M @ B.reshape(len(B), -1)).reshape(B.shape), 0, i)


def controls(f, box):
    A = np.zeros(tuple(int(i) + 1 for i in f.degrees()), dtype=object)
    for ix, c in f.to_dict().items():
        A[ix] = c
    A = integral(A)
    for i, (l, h) in enumerate(box):
        A = apply(A, matrix(A.shape[i] - 1, Q(l), Q(h)), i)
    return A


def cover(A, depth=0):
    if (A >= 0).all():
        return 1
    assert (
        depth < 58 and (A[tuple(slice(None, None, max(1, n - 1)) for n in A.shape)] >= 0).all()
    ), depth
    # Prefer the direction with the largest variation among low rows.
    mask = A < 0
    var = []
    for i, n in enumerate(A.shape):
        if n == 1:
            var.append(-1)
            continue
        L = np.moveaxis(A, i, 0)
        K = np.moveaxis(mask, i, 0)
        var.append(n * max(abs((L[1:] - L[:-1])[K[1:] | K[:-1]])))
    i = var.index(max(var))
    n = A.shape[i] - 1
    M = np.array(
        [[comb(k, j) << (n - k) for j in range(n + 1)] for k in range(n + 1)], dtype=object
    )
    return cover(apply(A, M, i), depth + 1) + cover(apply(A, M[::-1, ::-1], i), depth + 1)


def show(f, name):
    assert f
    box = [(0, 1)] * 3
    print(name, f.degrees(), cover(controls(f, box)), flush=True)
