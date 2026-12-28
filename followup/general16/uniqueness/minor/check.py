"""Exact integer checks for the determinant argument. Run without -O."""

from fractions import Fraction as Q
from math import comb
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")


def arithmetic():
    # Order 0, 2, 2.52, 2.56, 2.88, 2.92.
    B = [2500 - x * x for x in (0, 50, 63, 64, 72, 73)]
    M = [(22 * b + 199) % 399 - 199 for b in B]
    assert M == [-62, 0, 1, 0, 4, 6]
    print("B", B, "M", M)
    e = Q(1, 10**19)
    b = 4 - Q("6.35") / 4
    assert b == Q("2.4125") and 4 - Q("6.56") / 4 == Q("2.36")
    assert b + e - 2 < Q("0.18") * b
    assert b + 3 * e / 2 - Q("2.88") ** 2 / 2 < -Q("0.7") * (b + e)
    assert 3 + 6 * Q("0.18") < Q("2.1") ** 2
    assert max(map(abs, B)) + 2000 * e < 3000
    assert 625 + 1250 + 1250 * e / 16 < 2000
    for n, s, k, power in [(53, 52, 17, 75), (58, 57, 18, 40), (67, 65, 21, 19)]:
        H = n - 1 + 2 * (6**2 - 1) + 62**2
        assert H == 3913 + n
        assert (s - 1) * H < n * 62**2
        assert H < 399**2 and H**s < 399 ** (2 * (s - k + 1))
        assert 4**k * k**k * 3000**32 * 2000 ** (2 * (k - 16)) < 10 ** (2 * power * (k - 16))
        print("n H s k exponent", n, H, s, k, power)


def cap():
    e = Q(1, 10**19)
    assert Q("9.72") < Q("3.12") ** 2
    assert 4 * (Q("2.4125") + e) < Q("9.67")
    assert 4 - Q("9.67") / 4 > Q("1.58")
    assert (1 + 2 * e) / (3 - e * e) < Q(10001, 30000)

    v = [Q(1)]
    for x, y in [(10, 1), (10, 1), (2, 1), (2, 1), (30000, -10001)]:
        # x t + y in the P_j basis with dimension 15.
        u = [Q(0)] * (1 + len(v))
        for j, a in enumerate(v):
            u[j] += a * y
            u[j + 1] += x * a * (j + 13) / (2 * j + 13)
            if j:
                u[j - 1] += x * a * j / (2 * j + 13)
        v = u
    assert min(v) > 0
    ratio = sum(v) / v[0]
    assert 578 < ratio < 579
    print("Gegenbauer ratio", ratio, "multiplicity", comb(578, 2))


def atan(a, n):
    return sum(Q((-1) ** j, (2 * j + 1) * a ** (2 * j + 1)) for j in range(n))


def prediction():
    lines = (Path(__file__).resolve().parents[1] / "cyclic/data.txt").read_text().splitlines()
    D = Q(int(lines[0]), 10**12)
    lengths = [Q(int(x), 25) for x in lines[1].split()]
    assert lengths == list(map(Q, ["2", "2.52", "2.56", "2.88", "2.92", "3.12", "3.16"]))
    m = Q(int(lines[2].split()[0]), 10**6)
    coeffs = [Q(int(x), 10**10) for x in lines[3].split()]
    assert D == Q("0.242861210531") and m == Q("4846.075443")
    assert coeffs[1:3] == [Q("-0.0035739758"), Q("0.0140037180")]
    lo = 16 * atan(5, 6) - 4 * atan(239, 7)
    hi = 16 * atan(5, 7) - 4 * atan(239, 6)
    assert 3 < lo < hi < 4
    for i, t in [(1, 6626), (2, 5780)]:
        a = lengths[i]
        h2 = (
            (2**14 * m**2 * (1 + coeffs[i]) / (comb(14, 7) * D * a * 4**14)) ** 2
            * (4 - a * a / 4) ** 13
        )
        assert (hi * t / 100) ** 2 < h2 < (lo * (t + 1) / 100) ** 2
        print("axis", a, "common contacts between", Q(t, 100), "and", Q(t + 1, 100))


if __name__ == "__main__":
    arithmetic()
    cap()
    prediction()
    print("verified")
