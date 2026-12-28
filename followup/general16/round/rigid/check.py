"""Rational checks for rigidity of the contact stars at the proposed three-point data.
Only standard Python. The input is printed in the paper. Do not use -O.
"""

from fractions import Fraction as Q
from math import comb, isqrt
from pathlib import Path
import sys


D = Q(242861210531, 10**12)
R = [Q(x, 25) for x in (50, 63, 64, 72, 73, 78, 79)]
M = [
    Q(x, 10**6)
    for x in (
        4846075443,
        101465919070,
        17636148222,
        174008571218,
        507764649901,
        506974892554,
        522312000081,
    )
]
W = [
    1 + Q(x, 10**10)
    for x in (57624986, -35739758, 140037180, -52520585, 44561010, 108410841, -210686919)
]
ANG = [1 - a * a / 8 for a in R]
ALPHA = Q(7, 25)
RAD = Q(24, 25)
A = [Q(1, 18), Q(425, 1000), Q(578, 1000), Q(1, 2)]
B = [67, 35, 30, 27]


def dot(x, y):
    assert len(x) == len(y)
    return sum(a * b for a, b in zip(x, y))


def poly(n):
    """Normalized Gegenbauer polynomial in dimension 16."""
    out = [Q(0)] * (n + 1)
    for j in range(1 + n // 2):
        out[n - 2 * j] = Q(
            (-1) ** j * comb(n - j + 6, 6) * comb(n - j, j) * 2 ** (n - 2 * j), comb(n + 13, 13)
        )
    assert sum(out) == 1
    return out


def evaluate(p, t):
    return sum(x * t**j for j, x in enumerate(p))


def sign_check():
    coeff = [1, 0, 39, 120, 125, 920, 0, 1400]
    f = [sum(x * poly(n)[j] for n, x in enumerate(coeff) if j <= n) for j in range(8)]
    assert sum(f) == 2605
    assert max(evaluate(f, t) for t in ANG) < -Q(1, 20)
    assert min(ANG) > -ALPHA
    # Power series in u on each subinterval. u runs from zero to one.
    # The Bernstein coefficients control the values including the endpoints.
    for i in range(32):
        h = (1 - ALPHA) / 32
        a = -1 + i * h
        g = [h**k * sum(f[j] * comb(j, k) * a ** (j - k) for j in range(k, 8)) for k in range(8)]
        for j in range(8):
            assert sum(g[k] * Q(comb(j, k), comb(7, k)) for k in range(j + 1)) < 20
    print("Polynomial signs and upper bound 20 verified.")


def atan_part(d, terms):
    return sum(Q((-1) ** j, (2 * j + 1) * d ** (2 * j + 1)) for j in range(terms))


def moments():
    # Keep one common factor 1/pi. Numerators of integrals and masses
    # use rational lower and upper enclosures.
    pl = 16 * atan_part(5, 20) - 4 * atan_part(239, 21)
    ph = 16 * atan_part(5, 21) - 4 * atan_part(239, 20)
    assert 3 < pl < ph < 4 and ALPHA**2 + RAD**2 == 1
    theta_l = pl / 2 - 2 * atan_part(7, 21)
    theta_h = ph / 2 - 2 * atan_part(7, 20)

    # Integrate t^j (1-t^2)^(13/2) on [7/25,1].
    def integrals(theta):
        s = theta
        for n in range(2, 15, 2):
            s = ((n - 1) * s - ALPHA * RAD ** (n - 1)) / n
        powers = [s, RAD**15 / 15]
        for j in range(2, 5):
            powers.append((ALPHA ** (j - 1) * RAD**15 + (j - 1) * powers[j - 2]) / (j + 14))
        return powers

    lo = integrals(theta_l)
    hi = integrals(theta_h)
    assert all(0 < a <= b for a, b in zip(lo, hi))
    C = Q(2**14, comb(14, 7))
    atoms = []
    for t, r, m, w in zip(ANG, R, M, W):
        z = 1 - t * t
        v = C * M[0] * m * w * z**6 / (4 * D * r**14)
        k = 10**30
        s = isqrt(z.numerator * k * k // z.denominator)
        atoms.append((v * Q(s, k), v * Q(s + 1, k)))
    # Numerator for E sum of P_n over contact pairs per mean contact,
    # including the diagonal, before dividing by pi. Reverse the sign
    # on odd powers when reflecting the interval.
    out = []
    for n in range(5):
        p = poly(n)
        L, H = pl, ph
        for j, a in enumerate(p):
            x = (-1) ** j * a * C * M[0]
            L += min(x * lo[j], x * hi[j])
            H += max(x * lo[j], x * hi[j])
        for t, (l, h) in zip(ANG, atoms):
            x = evaluate(p, t)
            L += min(l * x, h * x)
            H += max(l * x, h * x)
        assert 0 < L < H
        out.append((M[0] * L / ph, M[0] * H / pl))
    a, b = out[0]
    assert 4846 < M[0] < 4847
    assert 0 < a - M[0] ** 2 and b - 2 * 4846 * M[0] + 4846**2 < 4000
    print("E (N - 4846)^2 < 4000.")
    for n in range(1, 5):
        a, b = out[n]
        hsq = b / poly(n)[-1]
        assert hsq < B[n - 1] ** 2
        print(f"E h_{n}^2 < {B[n - 1]}^2.")


def constants():
    assert 1 < 3 * A[2] ** 2
    assert (A[1] - ALPHA - Q(1, 10)) ** 2 * 576 > 1 and A[1] > ALPHA + Q(1, 10)
    c = ALPHA / 16 - Q(1, 288)
    assert c * 4600 - 60 > Q(5, 2)
    assert 4600 * (4600 - 2605) > 20 * 450000
    T = dot(A, B)
    assert 1 - Q(4000, 246**2) - T**2 / 3600 > Q(1, 4)
    print("Signed square margin > 5/2. Mean score > 1/4.")
    print("More than 112500 ordered pairs per star required at finitely many long angles.")


def compare():
    table = Path(__file__).resolve().parents[2] / "uniqueness" / "cyclic" / "data.txt"
    if table.exists():
        a, b, c, d = table.read_text().splitlines()[:4]
        assert int(a) == D * 10**12
        assert list(map(int, b.split())) == [25 * x for x in R]
        assert list(map(int, c.split())) == [10**6 * x for x in M]
        assert list(map(int, d.split())) == [(x - 1) * 10**10 for x in W]
        print("Input agrees with the symmetric three-point certificate.")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run with assertions enabled")
    sign_check()
    moments()
    constants()
    compare()
