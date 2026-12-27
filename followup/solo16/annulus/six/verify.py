"""Exact verification of the two-shell inequality using rational FLINT arithmetic."""

from flint import fmpq as Q, fmpq_poly as P, fmpq_mat as Matrix
from pathlib import Path
from math import prod
import json

x = P([0, 1])
ell = Q(23, 100000)
kap = (480 * ell - 1) / 72
cut = Q(127, 40)


def basis(D, d, N=16):
    # Z_j(t/sqrt(D)), scaled by sqrt(24) in odd degree only for D=24
    u = {1: 1, 16: 4, 24: 1, 36: 6}[D]
    b = 24 if D == 24 else 1
    B = [P([1]), x / u]
    for j in range(1, d):
        B.append(
            ((2 * j + N - 2) * x * B[-1] / (u * (b if j % 2 else 1)) - j * B[-2]) / (j + N - 2)
        )
    return B


def expansion(f, u=1, N=16):
    B = basis(1, f.degree(), N)
    out = [Q(0)] * len(B)
    for j in reversed(range(len(B))):
        out[j] = f[j] * u**j / B[j][j]
        f -= out[j] * B[j](x / u)
    assert not f
    return out


def sturm(f, a, b):
    # Check strict positivity, including both endpoints.
    assert f(a) > 0 and f(b) > 0
    S = [f, f.derivative()]
    while S[-1]:
        S.append(-(S[-2] % S[-1]))

    def changes(t):
        values = [p(t) for p in S if p(t)]
        return sum(r * s < 0 for r, s in zip(values, values[1:]))

    assert changes(a) == changes(b)
    print("Sturm degree", f.degree(), "interval", a, b, "no roots")


def reconstruct():
    tab = json.loads(Path(__file__).with_name("table.json").read_text())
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
    for t in (-3, -2):
        add(1, t, 0, True)
    for t in (-4, -3, -2, -1):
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
                rows.append((r, Q(v, 10**10)))
    A = Matrix([r for r, y in rows])
    b = Matrix([[y] for r, y in rows])
    assert len(rows) == 69 and A.det() != 0
    a = A.solve(b)
    assert A * a == b
    for j in range(23):
        u, v, w = [a[3 * j + i, 0] for i in range(3)]
        assert u > 0 and w > 0 and u * w > (24 if j % 2 else 1) * v * v
    print("Unique rational table, 23 positive definite blocks")
    K = [sum(a[3 * j + i, 0] * g for j, g in enumerate(B[i])) for i in range(3)]
    return K, [a[i, 0] for i in range(3)]


def joint():
    (f, g, h), (u, v, w) = reconstruct()
    p = f(-4)
    assert p > 0
    tests = [
        (-f, -x - 2, -3, -2),
        (p * (-x - 3) / 3 - f, 1, -cut, -3),
        (p * (-x - 3) - f, x + 4, -4, -cut),
        (-g, (-x - 1) * (x + 2) ** 2 * (x + 3) ** 2, -Q(4899, 1000), -1),
        (-h, (-x) * (x + 6) * prod((x + j) ** 2 for j in range(1, 5)), -6, 0),
    ]
    for top, bot, a, b in tests:
        f1, r = divmod(top, P([1]) if bot == 1 else bot)
        assert not r
        sturm(f1, a, b)
    assert Q(4899, 1000) ** 2 > 24
    v1 = 4320 * u + 61440 * v
    v2 = 4320 * v + 61440 * w
    q = 2 * v1 - f(4) - p
    assert 2 * v2 - h(6) == 1
    s = 4320 * (f(4) + p - v1) + 61440 * (h(6) - v2)
    assert s > 0 and q + s / 2 < 37 and q + s - 53 * p / 12 < Q(3854, 100)
    for name, value in [
        ("p", p),
        ("q", q),
        ("s", s),
        ("ordinary", q + s / 2),
        ("odd", q + s - 53 * p / 12),
    ]:
        print(name, (value * 10**6).floor(), "/ 10^6 rounded down")


def one():
    R = Q(3, 172) * (x + 3) * (x + 40) * x * (x * x - 1) * (x * x - 4)
    b = expansion(R, 4)
    assert b[0] == 1 and min(b) > 0
    a = expansion(x * (x + 2), 2)
    assert 4319 * a[0] > 2
    assert (4319 * a[0] - 2) ** 2 > 4319 * sum(a[i] ** 2 / b[i] for i in range(1, 3))
    F = x * (x - 1) * (x - 2) * (x + Q(18, 7)) * (x + 1) ** 2
    assert (Q(18, 7)) ** 2 > 4 * Q(33, 20)
    # First use x as a formal square root, then keep the even powers.
    c = [P([0]) for _ in range(7)]
    for j, t in enumerate(F):
        for i, z in enumerate(expansion(P([0] * j + [t]), 2)):
            c[i] += x**j * z

    def even(g):
        assert all(g[j] == 0 for j in range(1, len(g), 2))
        return P(list(g)[::2])

    f = 4319 * even(c[0]) - 2 * F(x / 2)
    penalty = even(sum(c[j] ** 2 / b[j] for j in range(1, 7)))
    sturm(f, Q(1, 4), Q(33, 20))
    sturm(f * f - 4319 * penalty, Q(1, 4), Q(33, 20))
    J = x * x * (x * x - 1) * (x * x - 4)
    assert 3 * J(cut) < J(4) == 2880
    cap = prod(15 * x + 9 - 4 * j for j in range(5))
    a = expansion(cap, 1, 15)
    assert min(a) > 0 and cap(1) / a[0] < 1559
    assert kap < 0 and 1 + 64 * kap + 406 * ell > 0
    cost = (2048 - 1558) * kap + 30 * (1 + 64 * kap + 406 * ell)
    assert cost < 5
    print("Single vacancy cap", cap(1) / a[0], "residual", cost)


if __name__ == "__main__":
    joint()
    one()
    print("Checks passed")
