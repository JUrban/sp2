"""Exact check of the two-sphere estimates with no assumption on opposites."""

import json, sys
from pathlib import Path
from math import prod

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "six"))
from verify import basis, sturm, x, Q, Matrix

ell = Q(27, 100000)
kap = (480 * ell - 1) / 72
eps = Q(6, 1000)


def reconstruct(tab=None):
    if tab is None:
        tab = json.loads(Path(__file__).with_name("joint.json").read_text())
    assert len(tab) == 23 and all(len(row) == 3 for row in tab)
    B = [basis(u, 22) for u in (16, 24, 36)]
    zeros = [[-2, -1, 0, 2], [-3, -2, -1, 0, 1], [-6, -4, -3, -2, -1, 0, 1, 2, 3]]
    rows = []

    def add(i, t, y=0, deriv=False):
        r = [0] * 69
        for j, g in enumerate(B[i]):
            r[3 * j + i] = g.derivative()(t) if deriv else g(t)
        rows.append((r, y))

    for i, zz in enumerate(zeros):
        for t in zz:
            add(i, t)
    for t in range(-3, 0):
        add(1, t, 0, True)
    for t in (-4, -3, -2, -1, 0):
        add(2, t, 0, True)
    add(0, 1, kap)
    add(1, 2, -ell / 2)
    add(1, 3, -kap / 2)
    add(2, 4, ell)
    r = [0, 0, -1] * 23
    r[1] += 8640
    r[2] += 122880
    rows.append((r, 1))
    for j, row in enumerate(tab):
        for i, v in enumerate(row):
            if v is not None:
                r = [0] * 69
                r[3 * j + i] = 1
                rows.append((r, Q(v, 10**13)))
    A = Matrix([r for r, y in rows])
    b = Matrix([[y] for r, y in rows])
    assert len(rows) == 69 and A.det() != 0
    a = A.solve(b)
    assert A * a == b
    for j in range(23):
        u, v, w = [a[3 * j + i, 0] for i in range(3)]
        if j == 0:
            u += eps
        assert w > 0
        assert u > 0 and u * w > v * v * (24 if j % 2 else 1)
    print("Unique rational table, all modified blocks positive semidefinite")
    K = [sum(a[3 * j + i, 0] * g for j, g in enumerate(B[i])) for i in range(3)]
    return K, [a[i, 0] for i in range(3)]


def joint():
    (f, g, h), (u, v, w) = reconstruct()
    p = f(-4)
    assert p > -Q(265, 100)
    t, rem = divmod(-g, -x * (x + 1) ** 2 * (x + 2) ** 2 * (x + 3) ** 2)
    assert not rem and Q(4899, 1000) ** 2 > 24
    sturm(t, -Q(4899, 1000), 0)
    test, rem = divmod(-h, (1 - x) * (x + 6) * prod((x + j) ** 2 for j in range(5)))
    assert not rem
    sturm(test, -6, 1)
    v1 = 4320 * u + 61440 * v
    v2 = 4320 * v + 61440 * w
    q = 2 * v1 - f(4) - p
    assert 2 * v2 - h(6) == 1
    s = 4320 * (f(4) + p - v1) + 61440 * (h(6) - v2)

    assert 0 < s < Q(3365, 100) and q < -Q(90, 100)
    print("q and s bounds in millionths rounded up", (q * 10**6).ceil(), (s * 10**6).ceil())

    print("Opposite contribution at least", (p * 10**6).floor(), "millionths")


def count():
    C1, C2, C3 = json.loads(Path(__file__).with_name("caps.json").read_text())
    for col, d, hi, pts, m in [
        (C1, 16, Q(1, 6), [Q(i, 6) for i in [2, 3, 4]], 132000),
        (C2, 15, -Q(1, 3), [Q(i, 15) for i in [-1, 3, 7]], 2300),
        (C3, 15, Q(3, 23), [Q(i, 23) for i in [7, 11, 15]], 55000),
    ]:
        assert col[0] == 10000 and min(col) >= 0
        f = sum(a * b for a, b in zip(col, basis(1, len(col) - 1, d)))
        assert all(f(i) < 0 for i in pts)
        sturm(-f, -1, hi)
        assert f(1) < m * col[0]
        print("Cap in dimension", d, f(1) / col[0])


def third():
    # Normalized sums over 4260 paired contacts and 20000 third-shell points.
    F, G, H = json.loads(Path(__file__).with_name("third.json").read_text())
    assert len(F) == len(G) == 8 and len(H) == 15
    for j in range(1, 8):
        assert min(F[j], H[2 * j]) > 0 and F[j] * H[2 * j] > G[j] ** 2 and H[2 * j - 1] > 0
    f = sum(k * z for k, z in zip(F, basis(16, 14)[::2]))
    # Z_{2j}(t/sqrt(32)), via Z_{2j}(x) in x^2.
    B = basis(1, 14)
    from flint import fmpq_poly as P

    g = sum(k * P([z[2 * i] / 32**i for i in range(8)]) for k, z in zip(G, B[::2]))
    h = sum(k * z for k, z in zip(H, B))
    assert all(f(j) < 0 for j in [0, 1, 2])
    sturm(-g, 0, 1)
    assert g(4) < 0 and g(9) < 0
    sturm(-h, -1, Q(3, 8))
    assert max(h(Q(j, 8)) for j in [4, 5, 6]) < 0
    assert f(4) == sum(F) and h(1) == sum(H)
    margin = F[0] + 2 * G[0] + H[0] - 2 * f(4) / 4260 - h(1) / 20000
    assert margin > 0
    print("Exclusion at 4260 and 20000, margin", margin)


if __name__ == "__main__":
    joint()
    count()
    third()
