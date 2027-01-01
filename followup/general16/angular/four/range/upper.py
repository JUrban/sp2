"""Rational Delsarte comparisons for unit vectors in dimension sixteen."""

from fractions import Fraction as Q
from law import product, combine


def coefficients(f):
    H = [{0: 1}, {1: 1}]
    for k in range(1, max(f)):
        v = combine({}, product({1: 1}, H[k]), Q(2 * k + 14, k + 14))
        H.append(combine(v, H[k - 1], -Q(k, k + 14)))
    b = [Q(0)] * len(H)
    g = f
    for i in reversed(range(len(b))):
        b[i] = Q(g.get(i, 0), H[i][i])
        g = combine(g, H[i], -b[i])
    assert not g
    return b


def poly(d):
    assert d in (8, 10, 12, 14, 16)
    if d == 8:
        h = {3: 440, 2: 210, 1: -15, 0: -6}
    elif d == 10:
        h = {4: 264, 3: 352, 2: 96, 1: -12, 0: -3}
    else:
        roots = (
            [-65839, -46363, -15163, 17609] if d == 12 else [-97423, -55957, -43615, -14941, 17639]
        )
        h = {0: 1}
        for z in roots:
            h = product(h, {1: 100000, 0: -z})
    f = product({0: -1, 1: 2}, product(h, h))
    if d in (8, 12):
        f = product(f, {0: 1, 1: 1})
    if d >= 12:
        # Force coefficients 10 and 11 to vanish.
        A, B, C = [coefficients(product(f, {j: 1})) + [0, 0] for j in [2, 1, 0]]

        def det(X, Y):
            return X[10] * Y[11] - X[11] * Y[10]

        b = det(C, A) / det(B, C)
        c = det(A, B) / det(B, C)
        print(d, "multiplier", b, c, "min", float(c - b * b / 4))
        assert b * b < 4 * c
        f = product(f, {0: c, 1: b, 2: 1})
    return f


def verify(d):
    f = poly(d)
    b = coefficients(f)
    assert b[0] > 0 and min(b) >= 0
    lim = sum(b) / b[0]
    assert sum(f.values()) == sum(b)
    print("degree", d, "ratio", lim, "approx", float(lim))
    return lim


if __name__ == "__main__":
    for d in (8, 10, 12, 14, 16):
        verify(d)
