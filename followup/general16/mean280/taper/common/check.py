"""Exact rational boxes for Lemma 3. Requires only the Python standard library."""

from fractions import Fraction as Q
from math import isqrt


M = 10**7


def lower(q):
    return Q(isqrt((q * M**2).__floor__()), M)


def upper(q):
    return lower(q) + Q(1, M)


def test(a, b, c, d):
    # h between a and b, mean between c and d.
    # Gamma has a concave denominator in h, increasing in the mean.
    s = lower((1 + c) / (1 - c))
    G = max(2 / (lower(1 + h) + s * lower(1 - h)) for h in (a, b))
    B = (1 - d) / (upper(1 - a) + upper(1 - d))
    K = upper(1 + d)
    bound = 0
    for t in (1, Q(7, 6)):
        r = (K * G - 2 * B) * t + B
        assert r >= 0
        bound = max(bound, r**2 + (1 - c) * t * G**2 / 2)
    return bound


def proof(a, b, c, d, target, level=0):
    assert level <= 40
    U = test(a, b, c, d)
    if U < target:
        return 1, level, U
    if b - a > d - c:
        m = (a + b) / 2
        children = ((a, m, c, d), (m, b, c, d))
    else:
        m = (c + d) / 2
        children = ((a, b, c, m), (a, b, m, d))
    r, s = (proof(*child, target, level + 1) for child in children)
    return r[0] + s[0], max(r[1], s[1]), max(r[2], s[2])


if __name__ == "__main__":
    for box in (
        (Q(0), Q(73, 100), Q(11, 100), Q(2, 11), Q(9, 11)),
        (Q(0), Q(77, 100), Q(0), Q(1, 8), Q(7, 8)),
    ):
        leaves, depth, bound = proof(*box)
        print("target", box[-1], "leaves", leaves, "maximum depth", depth)
        print("upper rounded up to 1e-8", -((-10**8 * bound).__floor__()))
