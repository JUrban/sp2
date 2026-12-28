"""A negative square at four points for the unmodified product extension.
Uses standard-library rational arithmetic. No numerical solver.
"""

import itertools
import sys
from fractions import Fraction as Q
from math import comb, isqrt
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "cyclic"))
from certificate import parameters


def root(x):
    j = isqrt((10**50 * x.numerator) // x.denominator)
    return Q(j, 10**25), Q(j + 1, 10**25)


def atan_part(r, n):
    return sum(Q((-1) ** i, (2 * i + 1) * r ** (2 * i + 1)) for i in range(n))


def second():
    d, a, m, w = parameters()

    def tri(i, j, k):
        return 1 + w[tuple(sorted((i, j, k)))]

    c = Q(2**14, comb(14, 7))  # angular constant in dimension 16 times pi
    cp = 1 / (2 * sum(Q(comb(6, i) * (-1) ** i, 2 * i + 1) for i in range(7)))
    assert a[:3] == [2, Q(63, 25), Q(64, 25)]
    r = a[0]
    types = []
    for j, k in itertools.product(range(3), repeat=2):
        score = ((8, -5, -5), (-5, 1, 1), (-5, 1, 0))[j][k]
        if not score:
            continue
        p = (r * r + a[j] ** 2 - a[k] ** 2) / (2 * r)
        u = a[j] ** 2 - p * p
        # The conditional mass is h sqrt(u)/pi.
        h = c * m[j] * m[k] * tri(0, j, k) * u**6 / (d * r * (a[j] * a[k]) ** 14)
        types.append((j, k, score, p, u, h))
    pi = 16 * atan_part(5, 20) - 4 * atan_part(239, 21)
    pir = 16 * atan_part(5, 21) - 4 * atan_part(239, 20)
    low = high = diag = Q(0)
    for _, _, score, _, u, h in types:
        lo, hi = root(u)
        diag += h * hi * score**2
        low += h * min(score * lo, score * hi)
        high += h * max(score * lo, score * hi)
    # On a transverse sphere in dimension 15 the angular density
    # is cp*(1-t^2)^6. The uniform tail contributes the constant
    # 1/2 plus an odd polynomial. Separate off that constant.
    mixed = Q(0)
    for (j, k, v, p, u, h), (l, o, y, b, s, g) in itertools.product(types, repeat=2):

        def z(r, p=p, b=b, u=u, s=s):
            # Cosine times sqrt(u*s).
            t = ((p - b) ** 2 + u + s - r * r) / 2
            assert t * t < u * s
            return t

        t = z(Q(16, 5))
        part = t * sum(Q(comb(6, i), 2 * i + 1) * (-t * t / (u * s)) ** i for i in range(7))
        for i in range(len(a)):
            t = z(a[i])
            part += (
                m[i] * tri(j, l, i) * tri(k, o, i) * (1 - t * t / (u * s)) ** 6 / (d * a[i] ** 14)
            )
        mixed += cp * v * y * h * g * part
    assert high < 0 and low >= -pi and pi < pir
    assert mixed < 0
    bound = diag / pi + max(low**2, high**2) / (2 * pi**2) + mixed / pir**2
    assert bound < -7855
    print("The first moment is between -1 and 0.")
    print("The proposed second moment is below -7855.")
    print("Direct product extension excluded for these data.")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run with assertions enabled")
    second()
