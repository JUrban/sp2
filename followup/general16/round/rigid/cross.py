"""Second check with python-flint via the angular antiderivative in Gegenbauer form."""

from flint import arb as A, ctx
from pathlib import Path
import math
import sys


def P(n, t, d=16):
    x, y = A(1), t
    for j in range(1, n + 1):
        x, y = y, ((2 * j + d - 2) * t * y - j * x) / (j + d - 2)
    return x


def integral(n, C):
    # Integral of P_n times the angular law on [-1,-7/25].
    t = A(7) / 25
    if n == 0:
        # sin(theta)^14 = 2^-14 (binom(14,7) + 2 sum (-1)^j binom(14,7-j) cos(2 j theta)).
        theta = t.acos()
        value = math.comb(14, 7) * theta
        for j in range(1, 8):
            value += (-1) ** j * math.comb(14, 7 - j) * (2 * j * theta).sin() / j
        return C * value / (1 << 14)
    return (-1) ** n * C * (1 - t * t).sqrt() ** 15 * P(n - 1, t, 18) / 15


def upper(n, t):
    f = lambda t: 1 + 39 * P(2, t) + 120 * P(3, t) + 125 * P(4, t) + 920 * P(5, t) + 1400 * P(7, t)
    if n == 0:
        assert f(t) < -A(1) / 20
    else:

        def box(lo, hi):
            if f(A(lo).union(A(hi)) / n) < 20:
                return 1
            m = (lo + hi) // 2
            assert lo < m < hi
            return box(lo, m) + box(m, hi)

        return box(-n, -7 * (n // 25))


def run():
    ctx.prec = 160
    stem = Path(__file__).resolve().parents[2] / "uniqueness" / "cyclic"
    rows = [list(map(int, l.split())) for l in (stem / "data.txt").read_text().splitlines()]
    d = A(rows[0][0]) / 10**12
    R = [A(j) / 25 for j in rows[1]]
    M = [A(j) / 10**6 for j in rows[2]]
    W = [1 + A(j) / 10**10 for j in rows[3]]
    assert R[0] == 2 and all(r > 2 and r < A(16) / 5 for r in R[1:])
    x = M[0]
    C = 1 / (A(1) / 2).gamma() / ((A(15) / 2).gamma()) * A(8).gamma()
    t = [1 - a * a / 8 for a in R]
    for v in t:
        upper(0, v)
    print("Subintervals checked", upper(25 * 2**18, 0))
    moments = []
    for n in range(5):
        h = x + x * x * integral(n, C)
        for a, b, w, v in zip(R, M, W, t):
            h += x * x * b * w * P(n, v) * C * (1 - v * v).sqrt() ** 13 / (4 * d * a**14)
        # Leading coefficient from the recurrence.
        for j in range(n):
            h = h * (14 + j) / (14 + 2 * j)
        moments.append(h)
    moments[0] += 4846 * (4846 - 2 * x)
    print("Mean squared deviation and four squared moment norms")
    for h, limit in zip(moments, [4000, 67**2, 35**2, 30**2, 27**2]):
        assert h < limit and h > 0
        print(h.str(14), "<", limit)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run with assertions enabled")
    run()
