"""Spend each sampling bound only once, across all retained modes."""

from sampling16 import J, R, Poly, ctx, ball, projections
from common import L, Q
from origin import coeffs
from minorant import entries

# Integer tenths, the two coefficients of a_j + b_j x
weights = {
    3: (1, 33),
    4: (-34, 519),
    5: (64, 1291),
    6: (4, 47),
    9: (4, -21),
    13: (-10, 77),
    16: (4, 120),
    17: (9, 123),
    18: (11, 125),
    19: (11, 128),
    21: (4, 129),
    23: (-3, 160),
    25: (3, 153),
    26: (8, 95),
    28: (9, 8),
    31: (-4, 29),
    34: (2, 144),
}
slope = Q("1404.28")


def assemble():
    # Project onto the reference Bessel profile. Bessel now applies
    # jointly in d before any individual bound on the integral.
    terms = [[] for _ in range(J + 1)]
    caps = [None] * (J + 1)
    err = R(0)
    for j, block in projections():
        for d, (h, rem) in block.items():
            lo = h[0] - sum(map(abs, h.coeffs()[1:])) - rem
            if lo > 0:
                raw = (h[0] + rem) / lo**2
                t = int((raw * 1000).upper().ceil().unique_fmpz()) + 1
                assert raw < R(t) / 1000
                if caps[d] is None or t < caps[d]:
                    caps[d] = t
            if j not in weights or d == 0:
                continue
            u, v = weights[j]
            a, b = R(u) / 10, R(v) / 10
            assert h[0] - rem > 0
            den = (h[0] + R(0, rem.abs_upper())).sqrt()
            pol = Poly([a, b]) * h * (1 / den)
            z = pol.coeffs()
            dev = sum(map(abs, z[L:])) + (abs(a) + abs(b)) * rem / den
            norm = sum(map(abs, z[:L]))
            err += dev * (2 * norm + dev)
            terms[d].append(z[:L])
            assert len(z) >= L
    assert len(terms) == J + 1 and all(0 < u < 19000000 for u in caps)
    assert err * 19000 < R("1e-10")
    print("extra tail", float(err * 19000), "terms", sum(map(len, terms)))
    return terms, [R(u) / 1000 for u in caps]


def cost():
    assert L == 48 and J == 192
    terms, K = assemble()
    table = coeffs()
    ctx.prec = 250
    tail = R("1e-12") + 2 * sum(abs(v) for row in table.values() for v in row[J + 1 :])
    assert tail * K[0] < R("1e-6")
    # Prescribed positive ratios for the diagonal bound.
    f = [R(1)] + [
        (R(".0675") ** 2 * R(".17") ** (2 * i - 2) + R("1e-10") * (i >= 2)).sqrt()
        for i in range(1, L)
    ]
    cost = [R(0)] * L
    cost[0] = R("2e-6") + sum(u * u for u, v in weights.values()) / R(100)
    cost[1] = sum(v * v for u, v in weights.values()) / R(100)
    assert sum(2 * u * v for u, v in weights.values()) == 100 * slope
    for d, k in enumerate(K):

        def row(i, j):
            x = table[i, j][d] if i + j < L else R(0)
            return x + sum(z[i] * z[j] for z in terms[d])

        u = [row(i, 0) for i in range(L)]
        first = sum(abs(u[i]) * f[i] for i in range(1, L))
        if u[0] > first:
            pivot = u[0]
        else:
            assert u[0] <= first and d > 0
            pivot = first + R("1e-30")
            cost[0] += k * (pivot - u[0])
        assert pivot > 0
        if d == 0:
            base = entries()[0]
            assert len(base) == L
            assert sum(abs(base[i] - u[i] / pivot.sqrt()) for i in range(L)) < R("1e-10")
        for i in range(1, L):
            for j in range(1, i + 1):
                t = row(i, j) - u[i] * u[j] / pivot
                if i == j:
                    if not t > 0:
                        cost[i] += k * abs(t)
                else:
                    v = abs(t) * k
                    cost[i] += v * f[j] / f[i]
                    cost[j] += v * f[i] / f[j]
    last = sum(abs(x) * R(".19") ** (2 * i) for i, x in enumerate(cost[2:]))
    print(
        "constant, linear, quadratic, fourth",
        float(cost[0]),
        float(slope),
        float(cost[1]),
        float(last),
    )
    assert cost[0] < 61 and cost[1] < 24700 and last < 89000


if __name__ == "__main__":
    assert __debug__
    cost()
    print("PASS")
