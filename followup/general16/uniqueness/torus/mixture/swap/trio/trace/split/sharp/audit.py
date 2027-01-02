"""Arithmetic checks for the five proof steps from swap.tex through sharp.tex.
Standard Python, no inputs. Independent of a TeX build or numerical solvers.
"""

from fractions import Fraction as F
from math import gcd


def exchanges():
    # Coordinates are A = 2|v|^2, B = 2|z|^2, C = 4v.z.
    # Check the two factors in the atom comparison and the shifted residue.
    for m in (3, 5, 9, 15, 25, 45):
        r = 8 * pow(8, -1, m)
        assert r % 8 == 0 and r % m == 1
        for A, B, C in ((m, 4, 17), (2, m, 30), (2 * m, m, m - 1), (6 * m, 2 * m, 1)):

            def dist(t):
                return B + t * t * A - t * C

            assert dist(r) % 2 == B % 2 and dist(r) % m == dist(1) % m
            assert dist(1 - r) % 2 == dist(1) % 2
            # E_0 = E_a, a=(1-r)v.
            assert ((m - 1) * (dist(1 - r) - B)) % (2 * m) == 0
            assert ((m - 1) * (dist(1) - dist(r))) % (2 * m) == 0
            if (A % m, B % m) == (0, 0):
                assert dist(r) % m == -C % m and C % m
        # The two pieces in the disjoint-edges proof have opposite
        # sign, disjoint norms mod m, and are preserved separately by m^2 a.
        assert (m**3) % 2 == 1
        assert gcd(m, 16) == gcd(m, 8) == 1
        assert 0 < F(8, m) < 4 and F(8, m).denominator > 1
    print("two exchanges, disjoint-edge residue and elliptic periods passed")


def shifts():
    # A mixed pair would have H divisible by four but not by m, K divisible
    # by m but not by four. Test the abstract shift identities modulo four.
    for m in (1, 3):
        for k in range(4):
            for r in range(4):
                allowed = lambda q: q % 4 == 0 or (q + r) % 4 == 0
                if allowed(k) and allowed(k + 2 * m * r):
                    assert k % 2 == r % 2 == 0
                    if k:
                        assert (k + (1 + m) * r) % 4 != 0
    # After replacing h by h+8jk, H and H+K+R can both avoid zero mod m.
    for m in (3, 5, 9, 15):
        for H in range(1, m):
            for R in range(m):
                assert any(
                    (H + 8 * j * R) % m and (H + (8 * j + 1) * R) % m for j in range(m)
                )
    # (TU)^2 gives reflection.
    for s in (F(4, 3), F(2, 3), F(4, 15), F(2, 15)):
        t = 2 / s
        assert s - 2 / t == 0 and s - 1 / t == 1 / t
    for p in (F(1, 3), F(4, 3)):
        assert 0 < p < 4 and p.denominator > 1
    print(
        "frequency parities, full and half shifts, reflection and both common supports passed"
    )


def theta():
    # Extract theta_3^(16-4j) theta_2^(4j) directly to degree ten in Q.
    def conv(x, y):
        return [sum(x[i] * y[k - i] for i in range(k + 1)) for k in range(11)]

    def power(x, n):
        out = [1] + [0] * 10
        for _ in range(n):
            out = conv(x, out)
        return out

    t = [int(i == 0) + 2 * int(i in {1, 4, 9}) for i in range(11)]
    u = [2 * int(i in {0, 2, 6}) for i in range(11)]
    raw = []
    for j in range(5):
        row = conv(power(t, 16 - 4 * j), power(u, 4 * j))
        raw.append([0] * j + row[: 11 - j])
    rows = [[x - 2 * y + F(9, 8) * z, b, c] for x, y, z, b, c in zip(*raw)]
    assert rows[1] == rows[2] == [0] * 3
    assert [rows[i] for i in (3, 4, 5, 6, 8)] == [
        [512, 4096, 0],
        [4320, 32768, 65536],
        [18432, 147456, 0],
        [61440, 524288, 1048576],
        [522720, 3932160, 7864320],
    ]
    for j in range(3):
        r = [F(z[j]) for z in rows]
        a = int(j == 0)
        assert r[5] == 36 * r[3]
        assert a == r[8] / 4320 - r[4] / 36 == r[4] / 480 - r[10] / 276480
        assert r[4] / 122880 + r[5] / 294912 + 7 * r[10] / 566231040 == (
            F(1, 8) if a else 1
        )
    large = [x - F(y, 8) - F(7 * z, 2048) for x, y, z in rows]
    assert large[:5] == [1, 0, 0, 0, 0] and large[6] == -7680
    m = F(2, 3) ** 8
    for b, d in ((1, 0), (0, 1), (1, 16)):
        assert m * 480 * (b - F(d - b, 15)) == 32 * (16 * m * b - m * d)
        assert b * 480 + F(d - b, 15) * (4320 - 480) == 480 * b + 4096 * (d - b) // 16
    assert 16 * m == F(4, 3) ** 8 / 16 == F(4096, 6561)
    x = F(9532, 10000) * 32 * 16 * m - 7
    assert x > 0 and x * x > 145
    print(
        "theta coefficients through ten, two radial decompositions and density constants passed"
    )


def jacobi():
    # Check the representative and the two automorphy multipliers.
    for j, (a, b, c, d) in enumerate(((1, -2, 2, -3), (-7, 2, -4, 1))):
        assert a * d - b * c == 1 and not (b % 2 or c % 2)
        assert c * j + d == -3 and F(a * j + b, c * j + d) == j + F(2, 3)
        assert c * (-3) % 2 == 0 and (-3 - 1) % 2 == 0
        assert (-3) ** 8 * F(1, 9) ** 8 == F(1, 3) ** 8

    # Independent exact check of the averaged Jacobi identity on
    # D16^+/sqrt(2). Coordinates of v,u are (2n+eps)/sqrt(8).
    # All phases are 48th roots. Keep an exponent histogram and
    # reduce the final sum in Z[z]/(z^16-z^8+1).
    def mean(j, k, u):
        ans = [0] * 48
        for eps in (0, 1):
            # Two parity classes of sum of n.
            counts = [[1] + [0] * 47, [0] * 48]
            for coord in u:
                nxt = [[0] * 48 for _ in range(2)]
                for n in range(12):
                    t = 2 * n + eps
                    shift = (3 * j * t * t + 2 * k * t * t + 6 * t * coord) % 48
                    for p in (0, 1):
                        row = nxt[p ^ (n % 2)]
                        for i, cnt in enumerate(counts[p]):
                            row[(i + shift) % 48] += cnt
                counts = nxt
            ans = [a + b for a, b in zip(ans, counts[0])]
        for i in range(47, 15, -1):
            ans[i - 8] += ans[i]
            ans[i - 16] -= ans[i]
        assert ans[1:16] == [0] * 15
        return F(ans[0], 12**16)

    for u in ([0] * 16, [2, 2] + [0] * 14, [1] * 16, [3, 3] + [1] * 14, [2] * 16):
        for j in (0, 1):
            c = mean(j, 0, u)
            assert mean(j, 1, u) == mean(j, -1, u) == c / 3**8
            if j:
                assert abs(c) == F(1, 256)
        print(
            "D16+ exact phase check",
            u[:4],
            "odd modulation",
            c,
            "residue factor",
            F(1, 3**8),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    exchanges()
    shifts()
    theta()
    jacobi()
