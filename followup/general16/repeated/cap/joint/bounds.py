"""Short analytic estimates for the projected-moment certificate."""

from math import comb, isqrt
from law import F, Q, b, a


def cap(k):
    # Polynomial f(t) = F_k(-t) in ascending powers of t.
    f = [0] * 8
    for i, c in [(1, 4), (3, -5), (5, 1)]:
        for j, t in enumerate((Q(103, 13) * k, 1, -k)):
            f[i + j] += t * c

    def move(r):
        return [
            sum(c * comb(i, j) * r ** (i - j) for i, c in enumerate(f) if i >= j) for j in range(8)
        ]

    C = move(3)
    D = sum(C)
    assert D == F(-4, k) and D > 0
    assert C[1] > sum(-j * C[j] for j in range(2, 8) if C[j] < 0)
    # The two convex quadratics apply outside the delicate six-member case.
    c, l = C[:2]
    q = sum(abs(x) for x in C[2:])
    print("slope", k, "D", D, "quadratic", c, l, q)
    e = 10**10
    for h in range(2, 8):
        if h == 6 and k:
            continue
        qq = q
        if h == 5 and k:
            assert (5 * Q(38, 100) + 3) ** 2 > 24
            assert sum(abs(C[j]) * Q(38, 100) ** (j - 2) for j in range(2, 8)) < 920
            qq = 920
        s = (Q(isqrt((9 + h * (8 - h)) * e * e) + 1, e) - 3) / h
        x = Q(isqrt(8 * h * (h + 1) * e * e), e) - 3 * h
        z = lambda L: h * c + l * L + qq * (8 - h - 6 * L + L * L) / (h + 1)
        V = max(h * c + l * s + qq * s * s, z(x), z(x + Q(1, e)))
        assert V < (D if not k else 2592 if h == 7 else 2212)
        print("size", h, "upper integer", V // 1 + 1)
    if k:
        assert 6 * c + l / 9 + q / 81 < 2212 and (18 + Q(1, 9)) ** 2 > 328
        assert Q(1471) * (1 - Q(2212) / D) > 110
        assert Q(1471, 20) / D > Q(3, 100)
        assert Q(1472) * (Q(2592) / D - 1) < 124
        assert Q(1472) * (8 * c / D - 1) < 248
    else:
        assert 8 * c == D
    if k == 0:
        return
    # Size six, centered very near the upper endpoint of the mean.
    r = Q(305505, 100000)
    assert (Q(3264, 1000) - 3) * 6 + 3 > 0
    assert ((Q(3264, 1000) - 3) * 6 + 3) ** 2 > 21
    assert Q(3264, 1000) - r < Q(21, 100) and r - 3 < Q(21, 100)
    B = move(r)
    q = 915
    assert sum(abs(B[i]) * Q(21, 100) ** (i - 2) for i in range(2, 8)) < q
    L = 6 * (3 - r)
    H = Q(3, 10**6)
    assert (6 * r + H) ** 2 > 336
    U = lambda u: 6 * B[0] + B[1] * u + q * (8 - 6 * r * r / 7 + (u * u - 2 * r * u) / 7)
    assert max(U(L), U(H)) < D - Q(1, 20)
    print("size 6 strict saving above 1/20")
    assert Q(19, 5) ** 2 + 9 - (Q(19, 5) + 3) ** 2 / 3 > 8


def tangent():
    # Input R>max(10.9,23.3 exp(min(2.1(t-.9),2(t-.9)))).
    top = lambda t: 1 + Q(69, 100) * (t - Q(9, 10))
    assert top(0) > 0 and b(1) > 0
    n = 5000
    gap = 1
    for i in range(n):
        l = Q(i, n)
        z = l - Q(9, 10)
        z = min(Q(21, 10) * z, 2 * z)
        term = lo = Q(1)
        for k in range(1, 8):
            term *= z / k
            lo += term
        lower = max(Q(109, 10), Q(233, 10) * lo)
        upper = Q(371, 10) * b(l) * top(Q(i + 1, n)) ** 4
        gap = min(gap, lower - upper)
    assert gap > Q(1, 1000)
    print("tangent cells", n, "saving above 1/1000")


if __name__ == "__main__":
    cap(0)
    cap(a)
    tangent()
    print("Cap and payment checks passed")
