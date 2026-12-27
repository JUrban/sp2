"""Exact weighted contact and marked-line estimates. Primary version."""

import sys, json
from pathlib import Path
from math import prod

home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parent / "average"))
import account as A
import projections as G
from account import D, x, Q, lam, odd, expansion

R = Q(3, 172) * (x + 3) * (x + 40) * odd
F = (x * x - 1) * (x * x - 4) * (Q(1, 4) - x * x / 20 - Q(11, 80) * x)
L = Q(2135, 10**7)
costs = [A.new, A.extra] + D.prices


def ramps(f, h):
    # f on [1,2], bounded above by h times each affine part of the weight
    D.sturm(h - f, 1, 2)
    for endpoint, part in [(1, x - 1), (2, 2 - x)]:
        q, r = divmod((Q(26 if endpoint == 1 else 53, 10) * h * part - f), part)
        assert not r
        D.sturm(q, 1, 2)


def charges():
    ramps(R(-x), Q(34, 10))
    ramps(D.R(-x), Q(334, 100))
    ramps(-F(-x), Q(8, 10))
    for Y, q, s, w, p, z in costs:
        table = (
            None
            if Y in [325, 340]
            else json.loads(((A.home if Y == 330 else D.home) / f"cert{Y}.json").read_text())
        )
        (f, _, _), _ = D.reconstruct(table)
        ramps(f(-x) + Q(p, 360000) * D.W, Q(z, 10000))
    print("All contact and two-shell charges accepted")


def marks():
    c = expansion(F, 4)
    assert c[0] == Q(35, 100) and F(4) == -198 and F(-4) == 0 and F(0) == 1
    assert all(F(t) == 0 for t in [-2, -1, 1, 2])
    assert not (F % ((x + 4) * (x + 2)))
    D.sturm(F // ((x + 4) * (-x - 2)), -4, -2)
    assert max(c[1:]) <= 0 and all(-c[j] <= Q(8, 100) * D.b[j] for j in (2, 4, 6))
    # Projection at scalar product one.
    w = expansion(prod(x + Q(1, 4) + i for i in range(-2, 3)), Q(15, 4), 15)
    c = [v / w[0] for v in w]
    assert min(c) > 0
    a = [-1527446, -10927008, -779799, 16389289, 3758640]
    f = 0
    cost = 0
    for j, k in enumerate(a, 1):
        b = D.basis(1, j, 15)[j]
        f += Q(k, 10**6) * sum(t * x**i / 15 ** (i // 2) for i, t in enumerate(b))
        cost += Q(k * k * (15 if j % 2 else 1), 10**12) / c[j]
    D.sturm(f - Q(9999, 10000), -2, 0)
    assert sum(c) * cost < 1344 * (cost + Q(9999, 10000) ** 2)
    print(
        "Hemisphere with product one bounded above by", sum(c) * cost / (cost + Q(9999, 10000) ** 2)
    )
    # Projection at scalar product two.
    f = x * (x * x - 1) / 24
    c = expansion(f, 3, 15)
    assert max(f(i) for i in range(-3, 2)) <= 0 and f(3) == 1
    assert c == [0, Q(5, 68), 0, Q(63, 68)]
    H = (x**3 - 13 * x) / 12
    assert H - 1 == (x + 3) * (x + 1) * (x - 4) / 12

    # sqrt(12) times the two odd spherical polynomials
    a = [0, -Q(185, 204), 0, Q(14, 17)]
    Z = D.basis(1, 3, 15)
    assert H == sum(a[j] * t * x**i / 12 ** (i // 2) for j in [1, 3] for i, t in enumerate(Z[j]))
    assert sum(12 * a[j] ** 2 / c[j] for j in [1, 3]) == 143
    assert lam * Q(31 * 1487, 10**5 * 2160) < L
    assert lam * Q(48, 1000) * (Q(29, 100) + Q(70, 4320)) < Q(15, 1000)
    print("Second projection and all three coefficients passed")


def extra():
    for row in G.rows[:3]:
        a, b = G.energy([G.P([q]) for q in row])
        assert G.N * a[0] > 8 and (G.N * a[0] - 8) ** 2 > G.N * 454 * b[0]
    print("Cost 454 for a product below -3.8")


if __name__ == "__main__":
    charges()
    marks()
    extra()
