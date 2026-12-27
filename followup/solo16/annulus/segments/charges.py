"""Incidence bounds, variance at a shared step and the final budget in rational arithmetic."""

from pathlib import Path
import sys
import json
from math import prod
from local import Q, x, Matrix, basis, kap, ell
from verify import expansion

peer = Path(__file__).resolve().parents[1] / "paired"
sys.path.insert(0, str(peer))
import marked

lam = 1 + Q(1, 10**13)
rate = Q(31, 100000 * 4320)


def exceptions():
    for a, r, k in [(3, 2, 85), (4, 1, 55)]:
        for t in (r, -r):
            assert marked.sign(lambda y: Q(k, 10**5) - marked.L(Q(a), y, t, 0, 1), 10) == 1
    print("Four exceptional projection comparisons passed")
    p = expansion(prod(3 * x - i for i in range(-3, 2)), N=15)
    assert min(p) > 0 and sum(p) == 408 * p[0]
    cost = 2 * rate * lam * (17 * 408 * 55000 + 11 * 4320 * 2300) / 100
    assert cost < Q(8, 10)
    print("Violation cost per unpaired step below", (cost * 1000).ceil(), "thousandths")


def variance():
    # Contact design control of the number of perpendicular steps
    b = expansion(Q(3, 172) * prod(x - i for i in [-40, -3, -2, -1, 0, 1, 2]), 4)
    a = expansion((x * x - 1) * (x * x - 4) / 4, 4)
    assert a == [Q(5, 12), 0, Q(-3, 4), 0, Q(136, 3)]
    assert b[2] == Q(765, 11) and b[4] == 680
    assert 4320 * (a[2] ** 2 / b[2] + a[4] ** 2 / b[4]) < 115**2 < 2 * 82**2
    assert 4320 * a[0] - 90 == 1710

    col = json.loads((peer / "count.json").read_text())
    t = 32 * x * x
    g = expansion(t * (t - 1) * (t - 4) * (t - 9))
    low = Q(624, 5)
    assert g[0] > low
    Z = basis(1, 8)
    J = sum(10000 * g[j] ** 2 / col[j] * Z[j] for j in [2, 4, 6, 8])
    nodes = [Q(i, 4) for i in range(3)]
    M = Matrix([[1, Z[4](u), Z[6](u)] for u in nodes])
    v = M.solve(Matrix([[J(u)] for u in nodes]))
    a, b, c = [v[i, 0] for i in range(3)]
    assert b < 0 and c < 0 and all(J(u) == a + b * Z[4](u) + c * Z[6](u) for u in nodes)
    assert J(1) - a - b - c > 0
    T = a + 2 * (J(1) - a - b - c) / 4314
    assert T < 710
    print("Variance coefficient at 4314 below", T.ceil())
    diff = low * 685000 - 40320 * 1710
    assert diff > 0 and diff**2 > 710 * 685000 * 525000 and 40320 < low * 326
    excess = 4320 * rate * 326 * 82 * 848 * lam / 4314
    assert excess < 2
    print("Excess cost per completed-set deficit below", (1000 * excess).ceil(), "thousandths")


def full():
    # Mixed moment formulas for squared length 8, including congruences.
    for a in [4, 8]:
        for p in range(a // 4 % 2, 9, 2):
            if p * p > 8 * a:
                continue
            s2 = Q(2160, 192) * (
                Q(8 * a * a + 4 * a * p * p, 30)
                - Q(a * a, 24)
                - Q(4 * (8 * a + 2 * p * p), 18)
                + Q(a, 4)
            )
            s3 = Q(2160, 48) * (
                Q(8 * a * p, 10) + Q(p**3, 15) - Q(a * p, 24) - Q(4 * 8 * p, 6) + Q(p, 4)
            )
            if a == 4:
                assert s2 == p * p - Q(113, 4) < -Q(1, 4)
            else:
                assert s2 == Q(49, 2) + 7 * p * p
                assert s3 == Q(177, 4) * p + 3 * p**3
                for d in [6, 14, 22]:
                    y = s2 + d * Q(1, 4)
                    # x=m1, y=m2, z=m3.
                    for x in range(min(4, p) * d + 1):
                        z = s3 + Q(x, 4)
                        if (z - x) / 6 != ((z - x) / 6).floor():
                            continue
                        assert (
                            y > min(4, p) * x or y * y > x * z or x * x > d * y or z > min(4, p) * y
                        )
    print("No positive multiple of 512 survives the mixed moments")


def totals():
    edge = lam * (
        (Q(13, 1000) * 132000 + Q(42, 100000) * 1210000) / 2160
        + Q(48 + 5 + 186 + 18, 100)
        + Q(8 * 55 * 66 * 41, 1000 * 4320)
    )
    assert edge < 4
    assert 0 < 1 + 64 * kap + 406 * ell and (2048 - 2300) * kap + 30 * (
        1 + 64 * kap + 406 * ell
    ) < Q(132, 10)
    assert (lam - 1) * 4320 * (4320 * abs(kap) + 132000 * ell) < Q(1, 100)
    print("Endpoint rate below", (edge * 1000).ceil(), "thousandths")
    gaps = []
    # Fix delta and use piecewise affinity in U between even breakpoints of d.
    # A possible kink from min(100*d+248,4320-d) is between 40 and 42.
    for delta in range(1, 4321):
        lo, hi = delta % 2, min(delta, 4320 - delta)
        for u in set([lo, hi] + [v - delta for v in [6, 8, 40, 42] if lo <= v - delta <= hi]):
            d = delta + u
            eta = delta - u
            L = (
                Q(132, 10)
                if delta == 1
                else Q(3365, 100) - Q(9, 10) * delta + Q(6, 1000) * delta**2 + Q(265, 100) * u
            )
            M = 685000 if d <= 6 else 1210000
            cost = (
                L
                + Q(delta, 100)
                + Q(983, 100) * eta
                + Q(48, 10) * u
                + rate * M * min(100 * d + 248, 4320 - d)
            )
            gaps.append((Q(368, 9) + Q(71, 100) - cost / delta, delta, u))
    assert min(gaps)[0] > Q(1, 2)
    print("Minimum margin and attaining (delta,U)", min(gaps))


if __name__ == "__main__":
    exceptions()
    variance()
    full()
    totals()
