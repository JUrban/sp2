"""Exact coefficients for the bivariate trigonometric recurrence."""

from fractions import Fraction as F
from math import lcm, comb, prod
from functools import lru_cache


@lru_cache(maxsize=None)
def coeff(p, q):
    assert p >= q >= 0 and p
    if p == q:
        return F(0), F((p - 1) * (p + 6) * (p + 10), 4 * (p + 4) * (p + 5) * (2 * p + 11))
    h = p - q
    a = F(p * (p + 11) * (h - 1) * (p + q + 12), (p + 5) * (p + 6) * h * (p + q + 11))
    b = F(q * (q + 11) * (q + 6), (p + q + 11) * (p + q + 12) * (q + 5) * h * h)
    return a, b


def relative_error(p, q, M):
    h = p - q
    a, b = coeff(p, q)
    e = F(h + 1)
    if not h:
        e += M[p, q - 1] + b * M.get((p, q - 2), 0)
    else:
        e += 2 * M[p - 1, q] + a * M.get((p - 2, q), 0) + b * h * h * M.get((p - 1, q - 1), 0)
    return (e.numerator + e.denominator - 1) // e.denominator


@lru_cache(maxsize=None)
def diagonal(p, q):
    h = p - q
    a = F(12 + 2 * q, 12 + q) * F(prod(range(13, 13 + q)), prod(range(p + 13, p + 13 + q)))
    y = []
    for j in range(h // 2 + 1):
        m = h - 2 * j
        y.append((2 if m else 1) * a)
        a *= F((h - j) * (q + 7 + j), (j + 1) * (p + 6 - j))
    return y


def confirm(bounds, limit=None):
    from turn import step

    M = {(0, 0): 0}
    for p in range(1, bounds[0] + 1):
        for q, t in enumerate(bounds[: p + 1]):
            if t < p:
                break
            M[p, q] = relative_error(p, q, M)
            if limit and p > limit:
                continue
            u, v, (G, A, B), L = step(p, q)
            a, b = coeff(p, q)
            if p == q:
                assert a == 0 and L[0][3] == 0 and b == G * B * L[0][4] ** 2
            else:
                h = p - q
                assert G == 1
                for i, (r, v0, v1, c, d, z) in enumerate(L):
                    assert r == i and v0 == (i < h) and v1 == (i > 0)
                    assert A * c * c == (a if 0 < i < h else 0)
                    assert B * d * d == b * (h - 2 * i) ** 2
                    assert c >= 0 and d * (h - 2 * i) <= 0
            norms = diagonal(p, q)
            for i, (r, v0, v1, c, d, z) in enumerate(L):
                assert z * (1 if i * 2 == p - q else 2) == norms[min(i, p - q - i)]
    print(
        "error exponent",
        max(M.values()).bit_length(),
        "min D",
        float(min(min(diagonal(p, q)) for p, q in M)),
    )
    print(
        "denominator lengths",
        max(
            lcm(a.denominator, b.denominator, 2 * 24 * 24).bit_length()
            for p, q in M
            if p
            for a, b in (coeff(p, q),)
        ),
    )
    print("cells", sum((p - q + 1) ** 2 for p, q in M))
    return M


if __name__ == "__main__":
    from fourtail import cutoffs
    from linecheck import read

    confirm(cutoffs(read("both2500.json")), 50)
