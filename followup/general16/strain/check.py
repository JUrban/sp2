"""Exact checks for the constants and the alternating tensor calculation."""

from fractions import Fraction as Q
from collections import Counter
from itertools import combinations, product


def need(test):
    if not test:
        raise ArithmeticError("check failed")


def dot_moments():
    # Average of (e.q)^(2j), uniform q on the sphere of radius two.
    m = [Q(1)]
    for j in range(1, 4):
        m.append(m[-1] * 4 * (2 * j - 1) / (16 + 2 * (j - 1)))
    a = Q(1, 10)
    mean = m[3] - (2 * a + 1) * m[2] + (a * a + 2 * a) * m[1] - a * a
    need(mean > 0)
    need(m[1] * 4320 == 1080)
    second = 4320 * 4 * m[1]
    fourth = 4320 * 4**2 * m[2]
    need(second == 4320 and fourth == 11520 and fourth - second > 2 * (4**4 - 4**2))
    print("Directional polynomial mean", mean)
    print("Products against a contact, second and fourth sums", second, fourth)
    scale = Q(16, 1080)
    need(scale / 2 == Q(1, 135) == Q(16**2, 4320 * 8))
    need(1 > Q(135, 136))
    print("First-order coefficient", scale / 2)


def radii():
    # These are upper limits for a few strict comparisons only.
    # This file does not compute the stability tolerance.
    R = Q(17321, 10000)
    e = Q(1, 100)
    t = Q(7, 4)
    d = Q(21, 10)
    need(R**2 > 3 and R + e < t)
    need(2 + e < d and d + t < 4 and d + t + 2 < 7)
    need(2 - t > Q(1, 5))
    need(Q(405, 100) + e < 7 and (7 - Q(405, 100) - e) ** 2 > 8)
    need((d + e) ** 2 < 6 and 2 + e < d)
    # Equality of squared distances for shared pairs, bounded by 14.
    need(4 * e * 28 < 2)
    need(t + 2 + e < Q(38, 10) and 2 * R < 4)
    need((7 - R - 2 * e) ** 2 > 8 and 2 * R < 4)
    need(8 + 498 * R < 871 and 499 * R < 865)
    need(Q(1048, 100) * Q(32, 21) ** 249 > Q(236, 1000) * 865**16)
    need(Q(3142, 1000) ** 8 / 40320 < Q(236, 1000))
    print("Chart radii and 250-layer comparison checked")


def contraction():
    # Expand twice the contraction with E_ij, one output coordinate at a time.
    # An elementary alternating tensor is indexed by i<k and j<l.
    # A monomial is a pair of multisets of differentiating indices.
    def mon(a, b):
        return tuple(sorted((tuple(sorted(a)), tuple(sorted(b)))))

    pairs = list(combinations(range(16), 2))
    for (i, k), (j, l) in product(pairs, repeat=2):
        terms = Counter()
        for u, v, r in ((i, k, 1), (k, i, -1)):
            for w, x, s in ((j, l, 1), (l, j, -1)):
                # d_v d_x (f_u f_w)
                terms[mon((u, x, v), (w,))] += r * s
                terms[mon((u, x), (w, v))] += r * s
                terms[mon((u, v), (w, x))] += r * s
                terms[mon((u,), (w, x, v))] += r * s
        # The sum on the right, with antisymmetry expanded directly.
        rhs = Counter({mon((i, l), (j, k)): 2})
        rhs[mon((i, j), (k, l))] -= 2
        need(terms == rhs)
    print("Tensor identity checked on", len(pairs) ** 2, "basis tensors")


if __name__ == "__main__":
    dot_moments()
    radii()
    contraction()
    print("PASS")
