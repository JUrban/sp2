"""Exact price test on the rank-ten profiles, standard library only."""

import sys
from pathlib import Path
from fractions import Fraction as Q
import math
import json

S = Path(__file__).resolve().parents[3] / "defect/interpolate/full/even/quad/reverse/rank/sums"
sys.path.insert(0, str(S))
import levels as s

# Normalized by their budgets so all four right sides are 4320.
A = (87275620, 5684692, 864015, 5963441)
N = 4320
f, w, r, p = [Q(x * N, 10**8) / u for x, u in zip(A, [Q(3, 4), Q(31, 32), N * N * Q(56, 117), 496])]
C = Q(315, 64)
T = Q(89040, 13)
V = Q(17535, 1664)
D = Q(56, 117) * N
q = Q(12, 5)


def profiles():
    b = {
        t: K for (K, _), t in zip(json.loads((S / "caps.json").read_text()), s.tests(), strict=True)
    }
    for d, l, h, K, M in s.types(b):
        if d == 5 and l >= Q(1, 2):
            # For these profiles the lower end is open.
            assert all(strict for u, v, _, strict, *_ in s.tasks() if u == 5 and v == l)
            K = min(K, 20)
        a = 1
        while a <= M:
            b1 = min(M, a + (a + 100) // 6)
            yield d, l, h, K, a, b1
            a = b1 + 1


def isolated():
    budget = Q(N * sum(A), 10**8)
    gap0 = f / 5040 + r * D * D / T
    gap1 = f / 5760 + r * D
    print("Budget", budget, "isolates", gap0, gap1, "at 76 paired", budget + 76 * (1 - gap1))
    assert T - Q(62160, 13) == D
    assert gap0 >= 1 and gap1 >= Q(881, 1000)
    assert budget + 76 * Q(119, 1000) < 4320


def data(row):
    d, l, h, K, a, b = row
    t = Q(a + b, 2)
    x = 1 / (5040 + C * t)
    y = 1 / (32 * K + 2 * t)
    z = (D + 2 * q * V * t) / (T + V * t)
    c = 1 / (1 + t / (64 * K * l * l))
    j = c / (K * l)
    U = (
        f * (2 * x - 5040 * x * x)
        + w * (2 * y - 32 * K * y * y)
        + r * (2 * D * z - T * z * z)
        + p * (d + c * (2 - c)) / K
    )
    e = min((U - 1) / a, (U - 1) / b)
    # Represent e_i+e_j+2H_ij by a dot product, clearing denominators separately.
    u = (e, 1, -2 * C * f * x, -4 * w * y, 2 * V * r * z, -p * j / 32)
    v = (1, e, x, y, z, j)

    def clear(t):
        common = math.lcm(*(Q(x).denominator for x in t))
        return tuple(int(k * common) for k in t)

    assert h * 10000 == int(h * 10000)
    return d, int(h * 10000), clear(u), clear(v)


def main():
    isolated()
    rows = list(map(data, profiles()))
    m = 0
    for i, (d, H, (a, b, c, e, f, g), _) in enumerate(rows):
        for D, G, _, (x, y, z, t, u, v) in rows[i:]:
            if d + D <= 15 and 4 * H * G >= 10000**2:
                assert a * x + b * y + c * z + e * t + f * u + g * v > 0
                m += 1
    print("Profiles", len(rows), "pair tests", m)
    print("PASS")


if __name__ == "__main__":
    assert __debug__
    main()
