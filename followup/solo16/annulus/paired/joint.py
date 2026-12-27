"""Exact check of the adjusted two-sphere bound and count at squared length 8."""

import json, sys
from pathlib import Path
from math import prod

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "six"))
from verify import basis, sturm, x, Q, Matrix

ell = Q(27, 100000)
kap = (480 * ell - 1) / 72
eps = Q(6, 1000)


def reconstruct():
    tab = json.loads(Path(__file__).with_name("joint.json").read_text())
    assert len(tab) == 23 and all(len(row) == 3 for row in tab)
    B = [basis(u, 22) for u in (16, 24, 36)]
    zeros = [[0, 2], [0, 1], [-6, -4, -3, -2, -1, 0, 1, 2, 3]]
    rows = []

    def add(i, t, y=0, deriv=False):
        r = [0] * 69
        for j, g in enumerate(B[i]):
            r[3 * j + i] = g.derivative()(t) if deriv else g(t)
        rows.append((r, y))

    for i, zz in enumerate(zeros):
        for t in zz:
            add(i, t)
    for j in range(1, 23, 2):
        for i in [0, 1]:
            r = [0] * 69
            r[3 * j + i] = 1
            rows.append((r, 0))
    for t in (-4, -3, -2, -1, 0):
        add(2, t, 0, True)
    add(0, 1, kap / 2)
    add(1, 2, -ell / 4)
    add(1, 3, -kap / 4)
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
        if j % 2:
            assert u == v == 0
        else:
            assert u > 0 and u * w > v * v
    print("Unique rational table, all modified blocks positive semidefinite")
    K = [sum(a[3 * j + i, 0] * g for j, g in enumerate(B[i])) for i in range(3)]
    return K, [a[i, 0] for i in range(3)]


def joint():
    (f, g, h), (u, v, w) = reconstruct()
    p = f(-4)
    assert p == f(4)
    test, rem = divmod(-h, (1 - x) * (x + 6) * prod((x + j) ** 2 for j in range(5)))
    assert not rem
    sturm(test, -6, 1)
    v1 = 4320 * u + 61440 * v
    v2 = 4320 * v + 61440 * w
    q = 2 * v1 - f(4) - p
    assert 2 * v2 - h(6) == 1
    s = 4320 * (f(4) + p - v1) + 61440 * (h(6) - v2)

    assert 0 < s < Q(335, 10) and q < -Q(92, 100)
    print("q and s bounds in millionths rounded up", (q * 10**6).ceil(), (s * 10**6).ceil())
    print("Positive half-product in full case")
    t = Q(1, 2)
    assert (3 * t - 1) * prod(t + 6 - j for j in range(10)) < 0


def count():
    col = json.loads(Path(__file__).with_name("count.json").read_text())
    assert len(col) == 31 and col[0] == 10000 and min(col) >= 0
    f = sum(c * v for c, v in zip(col, basis(1, 30)))
    assert all(f(1 - Q(j, 8)) < 0 for j in range(2, 5))
    sturm(-f, -1, Q(3, 8))
    assert f(1) < 1210000 * col[0]
    print("Shell-size bound", f(1) / col[0])


def totals():
    assert Q(55, 100) * Q(979, 1000) - Q(48, 100) > Q(5, 100)
    high = Q(55, 100) ** 2 * 43 * 41 / (4 * Q(5, 100) * 4320)
    assert high < Q(62, 100)
    item = (5200 + Q(55, 100) * 41) / 4320
    assert item < Q(121, 100)
    gaps = []
    for d in range(2, 4321, 2):
        cost = -Q(92, 100) + Q(335, 10 * d) + eps * d
        charge = Q(31, 100000) * 1210000 * min(193 * d, 4320 - d) / (4320 * d)
        gaps.append(Q(368, 9) + Q(71, 100) - cost - charge - Q(62, 100) - Q(121, 100) - 6)
    assert min(gaps) > 1
    print("Minimum energy margin per missing contact", min(gaps))


if __name__ == "__main__":
    joint()
    count()
    totals()
