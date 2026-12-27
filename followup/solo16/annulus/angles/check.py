"""Exact bounds for a continuous obtuse range. Primary implementation."""

import sys, json
from pathlib import Path

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "segments"))
from local import x, Q, basis, reconstruct, sturm, Matrix
from verify import expansion
from ends import check, tile

lam = 1 + Q(1, 10**13)
w = x * x * (x * x - 1) * (x * x - 4)
rate = Q(31, 100000 * 2160)


def local():
    (f, _, _), _ = reconstruct()
    assert f(-4) > -Q(26, 10)
    r, rem = divmod(-f(-x) - w / 800, x - 2)
    assert not rem
    sturm(r, 2, 3)
    print("Joint comparison on [2,3] passed")
    odd = x * (x * x - 1) * (x * x - 4)
    assert min(expansion(odd, 4)) >= 0
    assert min(expansion(odd * (x + 3), 4, 15)) >= 0
    p = expansion(odd * (x + 3), 4, 15)
    assert 2 * 2880 / p[0] < 3050
    Z = basis(16, 3)
    for a, b, j in [(Q(2, 5), Q(4, 5), 1), (Q(8, 65), Q(160, 65), 3)]:
        f = a - b * Z[j] - w / 360
        assert min(f(i) for i in [-2, -1, 0, 1, 2]) >= 0
        r, rem = divmod(f, x + 3)
        assert not rem
        sturm(r, -3, -2)
    print("Small-set bounds and 3050 perpendicular contacts passed")


def dimension():
    # Bound on unoriented integral contact lines. One dimension is immediate.
    bounds = [0, 1]
    for k in range(2, 17):
        f = x * x * (x * x - 4) if k <= 8 else w
        c = expansion(f, 4, k)
        assert min(c) >= 0 and c[0] > 0
        assert max(f(i) for i in [0, 1, 2]) <= 0
        bounds.append((f(4) / c[0]).floor())
    print("Lines by dimension", bounds)
    for n, b in [(4240, 6), (3920, 12), (3520, 36)]:
        for h in range(17):
            t = max(0, Q(624, 5) - Q(40320 * h, n))
            assert bounds[16 - h] <= b + Q(139, 1000) * t * t


def variance():
    g = expansion((32 * x * x) * (32 * x * x - 1) * (32 * x * x - 4) * (32 * x * x - 9))
    assert g[0] > Q(624, 5)
    z = basis(1, 8)
    col = json.loads((root / "paired/count.json").read_text())
    J = sum(10000 * g[j] ** 2 * z[j] / col[j] for j in [2, 4, 6, 8])
    nodes = [Q(i, 4) for i in range(3)]
    A = Matrix([[1, z[4](u), z[6](u)] for u in nodes])
    v = A.solve(Matrix([[J(u)] for u in nodes]))
    a, b, c = [v[i, 0] for i in range(3)]
    assert b < 0 and c < 0 and all(J(u) == a + b * z[4](u) + c * z[6](u) for u in nodes)
    assert a < -9199 and 2 * (J(1) - a - b - c) < 42717400
    print("Weighted variance comparison passed")
    assert rate * lam * 3050 * (2300 + 408) < Q(119, 100)
    print("Cost at the shared site below 1.19")


def endpoint():
    count = sum(check(tile(i, 4, 4), 72 * 10**8) for i in range(32, 96))
    print("Previous squared distance four passed on", count, "tiles")
    # Low at an endpoint, truncated at an interior closest site, high.
    l = 2 * (4320 * Q(72, 10000) + 132000 * Q(13, 1000) + 1210000 * Q(42, 100000))
    l += 2160 * Q(96 + 5 + 186 + 18, 100)
    t = 1210000 * Q(42, 100000) + 2160 * Q(48, 100)
    h = 5 * Q(55, 100) * Q(66, 10) * 41
    assert lam * (l + t + h) < 4320 * Q(31, 10)
    assert 2800 + Q(55, 100) * 41 < 4320 * Q(66, 100)
    print("Endpoint rate in thousandths rounded up", (lam * (l + t + h) / 4320 * 1000).ceil())


def mark(d):
    n = 4320 - d
    if d > 800:
        return rate * 1210000 * n / 2
    constant = 6 if d <= 80 else 12 if d <= 400 else 36
    return rate * 1210000 * (constant + Q(139, 1000) * (Q(42717400, n) - 9199))


def totals():
    # Scale the budget by 1000*4320*d. Use a further factor 9 for alpha.
    N = 1000 * 4320
    A = (Q(368, 9) + Q(71, 100)) * N
    assert A == A.floor()
    A = int(A)
    smallest = Q(100)
    count = 0
    for d in range(2, 4321, 2):
        price = int((mark(d) * N).ceil())
        for delta in range((d + 7) // 8, d + 1):
            u = d - delta
            # e_lower times d for the total, not the mean
            e = 8 * u * max(0, u - delta)
            if 5 * e > 2 * (u + 1) * u * d or 65 * e > (8 * u + 152) * u * d:
                continue
            if delta == 1:
                assert u == 1 and e == 0
                shell = 13200 * d
            else:
                shell = (33650 - 900 * delta + 6 * delta**2 + 2600 * u) * d - 450 * e
            D = (4320 - delta) * delta
            D0 = D - 452 * u
            even = (D - 2160 * u) * d + 270 * e
            other = ((660 + 10) * delta + 4290 * u) * d
            cost = 4320 * (shell + other) + 620 * D0 * d + 6000 * even + price * d
            margin = A * delta * d - cost
            assert 2 * margin > N * delta * d, (delta, u, margin)
            if margin * int(smallest.denominator) < int(smallest.numerator) * N * delta * d:
                smallest = Q(margin, N * delta * d)
                where = delta, u
            count += 1
    print(count, "pairs passed with margin at least", smallest, "at", where)


if __name__ == "__main__":
    local()
    dimension()
    variance()
    endpoint()
    totals()
