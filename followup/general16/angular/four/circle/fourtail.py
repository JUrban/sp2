"""Integer comparison for disjoint line pairs in large degrees."""

from math import isqrt, comb, prod
from fractions import Fraction as F
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from linecheck import read
import integral
from turn import dim


def ceilroot(x):
    return isqrt(x.numerator // x.denominator) + 1


def dimension(p, q):
    # Equivalent product expression for n=16.
    a = F((p + 7) * (q + 6) * (p - q + 1) * (p + q + 13), 7 * 6 * 13)
    a *= F(comb(p + 12, 11), 12) * comb(q + 11, 11)
    assert a == dim(p, q)
    return a.numerator


def estimate(data):
    N, B, t, Q = data
    assert N == 2500
    m = len(t)
    Z = 10**14
    P = [0] * m
    X = [[0] * m for _ in t]
    Y = [[0] * m for _ in t]
    cache = {}
    for (a, b, c, d, e, f), w in Q.items():
        i, j = t.index(abs(a)), t.index(abs(f))
        P[i] += w
        if b == c == d == e == 0:
            X[i][j] += w
            continue
        x = (B * B - a * a) * (B * B - f * f)
        v = (b * e - c * d) ** 2
        y = (
            B * B * (b * b + c * c + d * d + e * e)
            - 2 * B * (a * (b * c + d * e) + f * (b * d + c * e))
            + 2 * a * f * (b * e + c * d)
        )
        # tr(X'X)=y/x and det(X)^2=v/x
        if (x, y, v) not in cache:
            D = F(x - y + v, x)
            assert 0 < D < 1
            g = F(y - 2 * v, x) + F(2 * isqrt(v * (x - y + v) * Z**2), x * Z)
            assert g > 0
            cache[x, y, v] = ceilroot(Z**2 / (D**6 * g))
        Y[i][j] += w * cache[x, y, v]
    F0 = F(1, 2500)
    F1 = F(5)
    for K, U, o in [(X, F0, 1), (Y, F1, Z)]:
        M = [
            [(P[i] * U.numerator * o if i == j else 0) - U.denominator * K[i][j] for j in range(m)]
            for i in range(m)
        ]
        print("comparison", U, "pivot", integral.schur(M), flush=True)
    return (N - 2) * (N - 3) // 2, F0, F1


def safe(data, p, q):
    A, c0, c1 = data
    k = p + q + 12
    d = dimension(p, q)
    # Use pi>3. The displayed majorant is increasing in k
    # apart from the dimension factor.
    a = c0 * (k + 2) / 2
    b = c1 * c1 * F(2 * (k + 3), 3)
    margin = F(1, 20) if q <= 6 else F(17, 50)
    r = margin**2 * 91 * d / (A * A * comb(k + 3, 3))
    return r > a * a + b and (r - a * a - b) ** 2 > 4 * a * a * b


def cutoffs(data):
    bounds = estimate(data)
    last = []
    for q in range(41):
        p = q
        while not safe(bounds, p, q):
            p += 1
        last.append(p - 1)
        if p == q and q >= 7:
            # From here use the diagonal growth argument.
            break
    assert len(last) < 41
    print("last possible first parts", last)
    # For evaluation of small q we will also check p<80 explicitly.
    # Close under the recurrence.
    return list(
        reversed([max(last[i:] + ([79] if i <= 6 else [])) for i in reversed(range(len(last) - 1))])
    )


if __name__ == "__main__":
    print("compute to", cutoffs(read(sys.argv[1])))
