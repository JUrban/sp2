"""Dimension 16 angular budget for the two-direction shift proof."""

from fractions import Fraction as Q
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import angular as a

b = list(
    map(Q, ["1", "912/77", "765/11", "2880/11", "680", "181152/143", "15504/11", "620160/1001"])
)
c = list(
    map(Q, ["1", "144/11", "765/11", "3840/11", "680", "259488/143", "15504/11", "-620160/143"])
)
u2 = list(map(Q, ["4/81", "128/81", "4", "800/81", "4624/81"]))
K = Q(1088, 45)
B = Q(".0012")
e = Q(".00191")
p0 = Q(".32")
C = Q(".32")
T = Q(7, 4)
A = Q(6, 5)


def cap(t):
    return (t * t - A * A) * (t * t - Q(1, 4)) ** 2


def joint():
    alpha = list(
        map(Q, ["4/81", "43459/127575", "104/495", "55/1458", "34/405", "331993/28350", "646/55"])
    )
    assert sum(alpha) == K and min(alpha) >= 0
    assert min(alpha[i] * b[i] - u2[i] for i in range(5)) >= 0
    assert all(c[i] >= b[i] for i in range(7)) and c[7] == -7 * b[7]
    for j in range(1, 5):
        assert sum(u * a.zonal(l, 1 - Q(j, 2)) for l, u in enumerate(alpha)) == 0
    L = 540**2 * K * 5 / (768 * 4319)
    assert 13 * L < 12**2
    assert Q(16, 4320) * (1 + L / 4) < Q(".014")
    assert e**2 > 13 * B / 4319
    print("joint Gram cost", K, "phase bound 0.014; angular error < 0.00191")


def powers(P, rmax):
    xs = [Q(i, 3) for i in range(4)]
    v = a.solve([[a.zonal(d, t) for d in [0, 2, 4, 6]] + [P(8 * t * t)] for t in xs])
    norm = sum(t * t / b[2 * i] for i, t in enumerate(v) if i)
    assert norm <= rmax**2
    print("even polynomial coefficients", *v, "norm <=", rmax)
    return v[0]


def moment(i, j=0):
    return Q(
        math.prod(range(1, 2 * i, 2)) * math.prod(range(1, 2 * j, 2)) * 8 ** (i + j),
        math.prod(range(16, 16 + 2 * (i + j), 2)),
    )


def cap_moments():
    m = powers(lambda t: (t - A * A) * (t - Q(1, 4)) ** 2, 9)
    assert m == Q(273, 800)
    assert cap(T) < 13 and cap(Q(283, 100)) < 400
    assert m - 9 * e - 400 * Q(".007") * B > p0
    neg = max(A * A / 16, 4 * (A * A - Q(1, 4)) ** 3 / 27)
    assert m + 9 * e + neg < Q(".61")
    v2 = sum(Q(math.comb(2, i)) * (-Q(1, 4)) ** (2 - i) * moment(i, 1) for i in range(3))
    v4 = sum(Q(math.comb(4, i)) * (-Q(1, 4)) ** (4 - i) * moment(i, 2) for i in range(5))
    assert 36 * v4 < 25
    for d in [2, 4, 6]:
        assert math.comb(15 + d, d) - math.comb(13 + d, d - 2) <= 36 * b[d]
    assert (T * T - A * A) * (v2 + 5 * e) < C
    print("transverse expectation and mean square", v2, v4)
    m4 = powers(lambda t: (8 * t) ** 2, 250)
    assert (m4 + 250 * e) / 512 < Q(".09")
    m6 = powers(lambda t: 8 * t * (8 * t - 10) ** 2, 4100)
    assert (m6 + 4100 * e) / 15000 < Q(".016")
    p = Q(".61")
    assert (Q("3.52") - (5 - A * A) * p - Q(".016") * 13) ** 2 > (8 - A * A) * C * p
    assert Q("3.52") > (5 - A * A) * p + Q(".016") * 13
    bad = (13 - 2 * A * A) * 13 * 2 * 17000 / 4319 * Q(".014") * B
    assert p0 - (1 + C) ** 2 / (4 * (5 - T * T)) - bad > Q(".077")
    print("cap mass > 0.32; pair weight per first direction < 3.52; total transfer > 0.077")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    joint()
    cap_moments()
