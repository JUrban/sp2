"""Alternative shell calculations from finite harmonic sums and inhomogeneous linear equations."""

import json, sys
from pathlib import Path
from math import prod

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "six"))
from cross import R, base, plus, scale, solve, at, sign, zonal, invert, lin


def rows(M):
    f, g, h = [plus(*(scale(u, p) for u, p in zip(row, Z))) for row, Z in zip(M, base)]
    fixed = M[0][1::2] + M[1][1::2]
    taps = [at(f, i) for i in [0, 1, 2]] + [at(g, i) for i in range(4)]
    values = [at(h, t) for t in [-6] + list(range(-4, 5))]
    dv = [j * u for j, u in enumerate(h)][1:]
    return (
        fixed
        + taps
        + values
        + [at(dv, j) for j in range(-4, 1)]
        + [8640 * M[1][0] + 122880 * M[2][0] - at(h, 6)]
    )


def shell():
    data = json.loads(Path(__file__).with_name("joint.json").read_text())
    assert len(data) == 23 and all(len(r) == 3 for r in data)
    missing = [(i, j) for i in range(3) for j in range(23) if data[j][i] is None]
    M = [[R(t or 0, 10**13) for t in col] for col in zip(*data)]
    ell = R(27, 100000)
    k = (480 * ell - 1) / 72
    rhs = [0] * 22 + [0, k / 2, 0, 0, 0, -ell / 4, -k / 4] + [0] * 9 + [ell] + [0] * 5 + [1]
    cols = []
    fixed = rows(M)
    for i, j in missing:
        M[i][j] = R(1)
        cols.append([v - u for u, v in zip(fixed, rows(M))])
        M[i][j] = R(0)
    cols.append([v - u for u, v in zip(fixed, rhs)])
    assert len(cols) == 1 + len(rhs)
    for (i, j), v in zip(missing, solve(list(map(list, zip(*cols))))):
        M[i][j] = v
    assert rows(M) == rhs
    for j, (u, v, w) in enumerate(zip(*M)):
        if j == 0:
            u += R(3, 500)
        assert w > 0 and u * w >= v**2 and (j % 2 == 0 or u == v == 0)
    h = plus(*(scale(u, p) for u, p in zip(M[2], base[2])))
    # Separate interior roots at integers before testing each unit interval.
    for j in range(-6, 1):
        sign(scale(-1, h), j, j + 1)
    f, g, h = M
    q = 2 * (4320 * f[0] + 61440 * g[0] - sum(f))
    s = (
        4320 * 2 * sum(f)
        + 61440 * sum(h)
        - (4320**2 * f[0] + 2 * 4320 * 61440 * g[0] + 61440**2 * h[0])
    )
    assert q < -R(92, 100) and s < R(335, 10)
    p = R(1, 2)
    assert (3 * p - 1) * prod(p - j for j in range(-6, 4)) < 0
    print("Both tangent coefficients and the constant-block shift passed")


def cap():
    a = json.loads(Path(__file__).with_name("count.json").read_text())
    f = plus(*(scale(b, zonal(16, j, 1)) for j, b in enumerate(a)))
    sign(scale(-1, f), -1, R(3, 8), True)
    assert max(at(f, R(j, 8)) for j in range(4, 7)) < 0
    assert min(a) >= 0 and sum(a) < a[0] * 1210000
    print("Angular bound below 1210000")


def third():
    p = invert(15, lin([-2, -1, 0, 0, 1, 2]), 4)
    assert min(p) >= 0 and 2 * sum(p) / p[0] < 3050
    data = json.loads(Path(__file__).with_name("count.json").read_text())
    # Recover the expansion in Z_j(t/sqrt(32)) by interpolation in t.
    Z = [zonal(16, 2 * j, 32, True) for j in range(5)]
    row = lambda j: [at(b, j) for b in Z]
    z = solve([row(j) + [R(20160 if j == 4 else 0)] for j in range(5)])
    assert z[0] > 124 and sum(a * b for a, b in zip(row(5), z)) == 25 * 24 * 21 * 16
    A = [10000 * x * x / y for x, y in zip(z[1:], data[2:9:2])]
    # Evaluate the variance over the three possible angular moment vertices.
    F = [[at(zonal(16, j, 4), i) for i in [0, 1, 2]] for j in [0, 2, 4, 6, 8]]
    N = 4318
    for j in [1, 2, 3]:
        result = solve([r + [R(N - 2 if k == 0 else -2)] for k, r in enumerate(F[:4]) if k != j])
        v = [2 + sum(a * b for a, b in zip(row, result)) for row in F[1:]]
        assert v[j - 1] > 0 and sum(a * b for a, b in zip(v, A)) < 700 * N
    C = 124 - R(40320 * 3050, 1080000)
    assert C > 0 and C**2 > 700 * (R(121, 108) - 1)
    print("Third-shell estimate passed by the three moment vertices")


def totals():
    assert 55 * 979 > 53000
    assert R(55, 100) ** 2 * 43 * 41 * 5 < 4320 * R(62, 100)
    assert 5200 + R(55, 100) * 41 < 4320 * R(121, 100)
    A = R(368, 9) + R(71, 100) - R(783, 100) - R(1, 2)
    for r in range(1, 2161):
        loss = R(-92, 100) + R(335, 20 * r) + R(3, 250) * r
        amt = R(31, 100000) * (1080000 if r == 1 else 1210000) * min(100 * r + 124, 2160 - r) / 2160
        assert A > loss + amt / (2 * r)
    print("All 2160 positive-deficit comparisons passed")


if __name__ == "__main__":
    shell()
    cap()
    third()
    totals()
