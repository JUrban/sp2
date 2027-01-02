"""Small independent checks for mixture.tex.  Standard Python, no inputs."""

from math import gcd
from fractions import Fraction as F
from itertools import product


def multiply(x, y):
    return [sum(x[i] * y[k - i] for i in range(k + 1)) for k in range(5)]


def power(x, n):
    z = [1, 0, 0, 0, 0]
    for _ in range(n):
        z = multiply(x, z)
    return z


def coefficients():
    t = [1, 2, 0, 0, 2]
    u = [1, 0, 1, 0, 0]
    values = [1, -2, F(9, 8), F(-1, 8), F(-7, 2048)]
    p = [0] * 5
    for j, c in enumerate(values):
        w = multiply(power(t, 16 - 4 * j), power(u, 4 * j))
        for i in range(j, 5):
            p[i] += c * 16**j * w[i - j]
    assert p == [1, 0, 0, 0, 0] and sum(values) == -F(7, 2048)
    bound = F(9532, 10000)
    assert (2 * bound * F(4, 3) ** 8 - 7) ** 2 > 145 and 2 * bound * F(4, 3) ** 8 > 7
    print("density at the transformed cusp", sum(values), "strict ratio <", bound)


def odd_transform(m):
    # Test the odd calculation in a hyperbolic plane, paired by
    # (x,y).(s,t)=xt+ys.  Reduce root-of-unity sums to integer histograms.
    points = list(product(range(m), repeat=2))
    cone = [(x, y) for x, y in points if x * y % m == 0]
    raw = [0] * m
    for x, y in points:
        raw[(x * y) % m] += 1
    for s, t in points:
        counts = [0] * m
        for x, y in points:
            counts[(x * y - x * t - y * s + s * t) % m] += 1
        assert counts == raw
        if t != 0:
            # The transform of a horizontal affine line vanishes here.
            line = [0] * m
            for x in range(m):
                line[(x * t + s) % m] += 1
            g = gcd(t, m)
            assert line == [g if (r - s) % g == 0 else 0 for r in range(m)]
    j = pow(8, -1, m)
    assert 8 * j % m == 1
    print(
        "odd modulus",
        m,
        "isotropic elements",
        len(cone),
        "completed square, line passed",
    )


def binary_transform():
    # Cartan matrix of E8.  Lambda is E8/2, M=2E8, L=E8.  Binary
    # coordinates are coefficients in the simple root basis mod 2.
    edges = [(i, i + 1) for i in range(6)] + [(2, 7)]

    def q(v):
        return (v.bit_count() + sum((v >> i) & (v >> j) & 1 for i, j in edges)) % 2

    sign = [(-1) ** q(v) for v in range(256)]
    assert sum(sign) == 16
    for i in range(256):
        assert sum(sign[x] * sign[x ^ i] for x in range(256)) == 256 * (i == 0)
    # The subspace need not have maximal dimension.  For the full set
    # and a singular hyperplane verify the sign and factor of (4.1).
    for v in [0, next(x for x in range(1, 256) if q(x) == 0)]:
        support = [x for x in range(256) if q(x ^ v) == q(x)]
        for a in range(256):
            deg = sum(q(a ^ x) for x in support)
            assert len(support) - 2 * deg == 16 * (a in support)
        print(
            "binary example, active classes",
            len(support),
            "degree",
            sum(map(q, support)),
        )


def phase():
    # The E8 choice Lambda=E8/sqrt(2), M=sqrt(2)E8 is doubly
    # even.  With Lambda=M^*=Z/sqrt(2) and M=sqrt(2)Z, the
    # characteristic sign can be negative.  Test the implication
    # using the phase residues rather than representatives.
    for m in [3, 5, 9, 15]:
        signs = set()
        for d in [0, 2]:
            for u in range(8):
                # d=|g|^2 mod 4, u=2m h.g mod 8.
                if (u + m * d) % 4:
                    continue
                sign = (u // 2) % 2
                assert not u % 2 and sign == d // 2
                assert (m * m * d // 2) % 2 == sign
                signs.add(sign)
        assert signs == {0, 1}
        print("translation signs checked for modulus", m)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    coefficients()
    for m in [3, 5, 9, 15]:
        odd_transform(m)
    binary_transform()
    phase()
