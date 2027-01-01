"""Check the prices again with fixed point intervals and normalized polynomials."""

from fractions import Fraction as Q
import os, sys
from pathlib import Path
from itertools import product

s = Path(__file__).resolve().parents[3] / "defect/interpolate/full/even/quad/reverse/rank/sums"
os.chdir(s)
sys.path.insert(0, str(s))
import audit

scale = 10**14
one = 10**8
a, b, c, d = 87275620, 5684692, 864015, 5963441
sumcap = Q(4320 * (a + b + c + d), one)
assert a * Q(8, 7) + c * Q(16, 53) >= one
assert sumcap + 76 * (1 - Q(a + c, one)) < 4320
print("Target upper", sumcap + 76 * (1 - Q(a + c, one)))


def polynomials():
    polys = [[Q(1)], [Q(0), Q(1, 4)]]
    for k in range(1, 7):
        t = [0] + [(14 + 2 * k) * x / 4 for x in polys[-1]]
        for j, v in enumerate(polys[-2]):
            t[j] -= k * v
        polys.append([x / (k + 14) for x in t])
    for u in [False, True]:
        t = list(map(Q, [0, 12, 4, -15, -5, 3, 1]))
        if u:
            t = [a - Q(103, 39) * b for a, b in zip([Q(0)] + t, t + [Q(0)])]

        def ev(x):
            return sum(c * x**j for j, c in enumerate(t))

        t = [x / ev(4) for x in t]
        assert ev(4) == 1 and all(ev(x) == 0 for x in range(-3, 3))
        assert ev(Q(1, 2)) == (Q(-167, 108544) if u else Q(1, 1024))
        assert ev(-4) == (Q(-37, 53) if u else Q(1, 7))
        for k in range(len(t) - 1, 0, -1):
            v = t[k] / polys[k][k]
            assert v >= 0
            for j, h in enumerate(polys[k]):
                t[j] -= v * h
        assert t[0] == (Q(1, 14310) if u else Q(1, 3780))
    print("Zonal checks passed")


def lower(x):
    return int(x * scale // 1)


def upper(x):
    return -lower(-x)


def row(n, l, h, K, M):
    h = int(10**4 * h)
    v = 1
    while v <= M:
        w = min(M, v + (100 + v) // 6)
        t = Q(v + w, 2)
        f = 1024 / (1024 + t)
        g = 1 / (32 * K + 2 * t)
        r = (Q(16, 53) + Q(24, 5) * Q(167, 108544) * t) / (1 + Q(167, 108544) * t)
        p = 64 * K * l * l / (64 * K * l * l + t)
        z = p / (l * K)
        vertex = (
            Q(8, 7) * a * (1 - (1 - f) ** 2)
            + Q(4320 * 32, 31) * b * g * (2 - 32 * K * g)
            + Q(53, 16) * c * r * (Q(32, 53) - r)
            + Q(270, 31) * d * (n + 1 - (1 - p) ** 2) / K
        )
        slack = min((vertex - one) / v, (vertex - one) / w)
        yield n, h, lower(slack), upper(f), upper(g), lower(r), upper(z)
        v = w + 1


def run():
    polynomials()
    jobs, classes = audit.catalog()
    table = audit.angles(jobs)
    points = []
    for n, l, h, k, m in classes:
        K = table.get(k, k)
        if n == 5 and l >= Q(1, 2):
            K = min(20, K)
        assert h * 10000 == int(h * 10000)
        points.extend(row(n, l, h, K, table.get(m, m)))
    nr = 0
    # Charge on an oriented incidence plus the reversed one.
    j = 2 * Q(8, 7) * a / 1024
    k = 4 * Q(4320 * 32, 31) * b
    u = 2 * Q(53, 16) * c * Q(167, 108544)
    v = Q(270, 31) * d / 32
    from math import lcm

    D = lcm(*(x.denominator for x in (j, k, u, v)))
    j, k, u, v = [int(D * x) for x in (j, k, u, v)]
    for n, H, s, f, g, r, z in points:
        for m, h, t, i, y, e, o in points:
            if n + m >= 16 or H * h < 25000000:
                continue
            nr += 1
            assert (s + t) * scale * D + u * r * e > j * f * i + k * g * y + v * z * o
    print("Ordered comparisons", nr)
    print("PASS")


if __name__ == "__main__":
    assert __debug__
    run()
