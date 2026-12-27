"""Rational checks on cap bounds, the mixed spherical polynomial and the price table."""

from pathlib import Path
import json, sys
from math import isqrt

home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parent / "six"))
from verify import Q, x, basis, expansion, sturm

c = Q(389, 200)
h = Q(583, 2000)
mu = Q(5, 72)


def verify():
    data = json.loads((home / "contacts.json").read_text())
    assert list(map(len, data)) == [8, 5, 4, 4, 4]
    assert all(type(v) == int for row in data for v in row)
    y, z, a, b, d = [[Q(v, 10**8) for v in row] for row in data]
    assert min(y + z + a + b) >= 0 and all(i * j > k * k for i, j, k in zip(a, b, d))

    def form(row, dim=15):
        return sum(t * v for t, v in zip(row, basis(1, len(row), dim)[1:]))

    f = y[0] - form(y[1:], 16)(x / 4)
    assert y[0] <= Q(11, 1000) and sum(y[1:]) <= 41
    assert min(f(t) for t in [-1, 0, 1, 2]) >= 0
    sturm(f, -4, -2)
    sturm(f - Q(53, 10) * (x + 2), -2, -c)
    assert h == Q(53, 10) * (2 - c)
    # First project a defect neighbor at v perpendicular to v.
    r = c * c / 4
    s = 4 - r
    Z, A, B, C = map(form, (z, a, b, d))
    assert 1 + sum(z) < 500 and h * 499 < 146
    assert sum(a) * sum(b) < 1511
    sturm(-1 - Z, -1, (-c - r) / s)
    for j in range(-1, 3):
        l = Q(j - 1, 3)
        u = (j - r) / s
        assert A(l) < 0
        sturm(-1 - Z, l, u)
        sturm(-B, l, u)
    for j in [0, 1]:
        t = (c / 2 + j) ** 2 / (3 * s)
        e = 10**9
        end = Q(isqrt(int((t * e * e).floor())), e)
        assert end**2 <= t
        sturm(-1 - C, Q(-1 - j, 3), -end)
    # Projection estimates, including extreme partners.
    assert 2 * c**2 / 3 - 4 > -c and 32 / (16 - c * c) - 4 > -c
    assert 2 * ((c - 1) / 2) ** 2 / (4 - (c + 1) ** 2 / 4) - 3 > -1 - c
    assert 12 * ((c + 1) ** 2 - 8) > 8
    assert 3 * (4 - 2 * c) < 1 and 2 * (1 + c) > 5
    assert 8 * 14 * 16 + 30 * 11 < 204 * 11
    # Lower estimate for the weighted contact incidence.
    F = x * (x * x - 1) * (x + 2) ** 2 / 96
    R = Q(3, 4) * (x + Q(283, 100)) * x * (x * x - 1) * (x * x - 4)
    t = expansion(F, 4)
    u = expansion(R, 4)
    assert F(2) == 1 and F(4) == Q(45, 2) and t[0] == mu
    assert min(u) > 0 and u[0] == 1
    assert all(0 <= a <= Q(54, 1000) * b for a, b in zip(t[1:], u[1:]))
    print("Projected size < 500, product < 1511, weighted degree at most 41 + .011(U-1)")
    print("Moment ratio at most .054")


if __name__ == "__main__":
    verify()
