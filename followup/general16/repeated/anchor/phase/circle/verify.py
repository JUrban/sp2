"""Integer comparisons for the short-shift weights. Python 3 standard library.

We use the unnormalized Bernstein basis X^i (1-X)^(d-i). All values
have common positive denominators which can be omitted from signs.
"""

import json, sys
from fractions import Fraction
from itertools import product
from math import comb, lcm
from pathlib import Path

if not __debug__:
    sys.exit("Run with assertions enabled")

L = 10**10


def power(d, j, x, y, z):
    # Bernstein vector in degree d of (x*(1-X)+y*X)^j * z^(d-j)
    out = [0] * (d + 1)
    for i in range(j + 1):
        a = comb(j, i) * x ** (j - i) * y**i * z ** (d - j)
        for k in range(d - j + 1):
            out[i + k] += a * comb(d - j, k)
    return out


def check(a, b, n, rows, coeff):
    assert 0 <= a < b <= 720 and 6 <= n <= 40 and n % 2 == 0
    assert len(rows) == 6 and len(coeff) == 11
    m = n // 2
    for v in rows + coeff:
        assert all(type(u) == int for u in v)
    assert all(len(v) == n + 1 for v in rows)
    assert all(len(v) == m + 1 for v in coeff)
    A, B, C, D, F, J = rows
    for v in B, C, J:
        assert v[0] == v[n] == 0
    total = 0
    for i in range(n + 1):
        assert A[i] >= abs(B[i]) + abs(C[i])
        assert F[i] >= abs(J[i])
        assert D[i] >= 0
        total += (1 if i in (0, n) else 2) * (256 * (A[i] + F[i]) + 120 * D[i])
    cost = Fraction(total, L * 2 * n * 256)
    assert cost <= Fraction(9046, 10000), (a, b, cost, float(cost))

    # Coverage. Evaluate Bernstein coefficients on the w interval and
    # the four intervals for the normalized squared projection on v.
    Z = [power(3, k, a * a, b * b, b * b) for k in range(4)]
    ncover = 0
    for q in (0, 1):
        for i in range(m + 1):
            j = abs(m - i - q * n)
            p = [v[i] for v in coeff]
            for u in range(4):
                t = [x[u] for x in Z]
                base = 16 * ((A[j] + q * D[j]) * t[0] + F[j] * t[1]) - 256 * L * t[0]
                base += sum(t[k] * s * p[4 * q + k] for k, s in enumerate([120, 30, 18, 15]))
                if q == 0:
                    assert base >= 0
                    ncover += 1
                else:
                    for h in range(4):
                        W = [power(2, k, h, h + 1, 2) for k in range(3)]
                        for e in range(3):
                            x, y, z = [w[e] for w in W]
                            bound = (
                                x * base
                                + 56 * x * t[0] * p[8]
                                + (12 * x + 8 * y) * t[1] * p[9]
                                + (6 * x + 12 * y - 4 * z) * t[2] * p[10]
                            )
                            assert bound >= 0, (a, i, u, h, e, bound)
                            ncover += 1

    # Root comparison. Work in phase units 1/U.
    U = lcm(1000, 2 * n)
    step = U // n
    top = min(U, (1415 * b // 1000 + 1) * (U // 1000))
    assert top == U or (1000 * top) ** 2 >= 2 * (U * b) ** 2

    def at(v, p, odd=False):
        if len(v) == m + 1:
            assert 0 <= p <= U // 2
            y = p
            s = 1
        else:
            y = (p - U // 2) % (2 * U)
            s = -1 if odd and y > U else 1
            y = min(y, 2 * U - y)
        j, r = divmod(y, step)
        return s * (v[j] * (step - r) + (v[j + 1] * r if r else 0))

    def testvec(q, odd, u, t):
        y = q * U + u
        out = [-3 * at(v, u) for v in coeff[4 * q : 4 * q + 4]]
        if odd:
            for j in range(3):
                out[j] -= 3 * at(coeff[8 + j], u)
        for e in (-1, 1):
            z = y + e * t
            out[0] += 3 * (at(A, z) + e * at(B, z, True) + 2 * odd * at(D, z)) + (-1) ** q * e * at(
                C, z, True
            )
            out[1] += 12 * (at(F, z) + e * at(J, z, True))
        return out

    ntest = 0
    for t0 in range(0, top, step // 2):
        t1 = min(top, t0 + step // 2)
        W = [power(6, 2 * k, t0 * 1000, t1 * 1000, U * b) for k in range(4)]
        for slope in (-1, 0, 1):
            # A breakpoint in u, u+t or u-t. Endpoints included.
            lo = -min(slope * t0, slope * t1)
            hi = U // 2 - max(slope * t0, slope * t1)
            for x in range(-(-lo // step) * step, hi + 1, step):
                u0 = x + slope * t0
                u1 = x + slope * t1
                for d in (-1, 0, 1):
                    assert abs((u0 + d * t0) // step - (u1 + d * t1) // step) <= 1
                    assert (max(u0 + d * t0, u1 + d * t1) - 1) // step <= min(
                        u0 + d * t0, u1 + d * t1
                    ) // step
                for q, o in ((0, 0), (1, 0), (1, 1)):
                    z = [0] * 8
                    for i, (u, t) in enumerate(((u0, t0), (u1, t1))):
                        P = testvec(q, o, u, t)
                        for v, w in zip(P, W):
                            for j, y in enumerate(w):
                                z[i + j] += v * y
                    assert min(z) >= 0, (a, b, q, o, u0, t0, z)
                    ntest += len(z)
    return cost, ncover, ntest


if __name__ == "__main__":
    l = 0
    mx = 0
    one = two = 0
    for row in Path(__file__).with_name("weights.json").read_text().splitlines():
        a, b, n, W, P = json.loads(row)
        assert a == l
        l = b
        cost, c, t = check(a, b, n, W, P)
        mx = max(mx, cost)
        print(a, b, n, c, t, cost)
        one += c
        two += t
    assert l == 720
    print("Maximum", mx)
    print("Coverage", one, "Root inequalities", two)
