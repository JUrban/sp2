"""Alternative shell calculations from finite harmonic sums and inhomogeneous linear equations."""

import json, sys
from pathlib import Path


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "six"))
from cross import R, base, plus, scale, solve, at, sign, zonal


def rows(M):
    f, g, h = [plus(*(scale(u, p) for u, p in zip(row, Z))) for row, Z in zip(M, base)]
    fixed = [at(f, i) for i in [-2, -1]]
    taps = (
        [at(f, i) for i in [0, 1, 2]]
        + [at(g, i) for i in range(-3, 4)]
        + [at([j * a for j, a in enumerate(g)][1:], i) for i in [-3, -2, -1]]
    )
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
    rhs = [0] * 3 + [k] + [0] * 6 + [-ell / 2, -k / 2] + [0] * 12 + [ell] + [0] * 5 + [1]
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
        assert w > 0 and u * w > v**2 * (1 if j % 2 == 0 else 24)
    h = plus(*(scale(u, p) for u, p in zip(M[2], base[2])))
    # Separate interior roots at integers before testing each unit interval.
    for j in range(-6, 1):
        sign(scale(-1, h), j, j + 1)
    g = plus(*(scale(u, p) for u, p in zip(M[1], base[1])))
    assert R(49, 10) ** 2 > 24
    for a, b in [(-R(49, 10), -3), (-3, -2), (-2, -1), (-1, 0)]:
        sign(scale(-1, g), a, b)
    f, g, h = M
    f4 = sum(f[::2]) - sum(f[1::2])
    assert f4 > -R(265, 100)
    q = 2 * (4320 * f[0] + 61440 * g[0]) - sum(f) - f4
    s = (
        4320 * (sum(f) + f4)
        + 61440 * sum(h)
        - (4320**2 * f[0] + 2 * 4320 * 61440 * g[0] + 61440**2 * h[0])
    )
    assert q < -R(90, 100) and s < R(3365, 100)
    print("Both tangent coefficients, the opposite cost and the constant-block shift passed")


def cap():
    a, b, c = json.loads(Path(__file__).with_name("caps.json").read_text())
    for d, r, m, u, pts in [
        (16, a, 132000, R(1, 6), [R(1, 3), R(1, 2), R(2, 3)]),
        (15, b, 2300, -R(1, 3), [R(i, 15) for i in [-1, 3, 7]]),
        (15, c, 55000, R(3, 23), [R(i, 23) for i in [7, 11, 15]]),
    ]:
        f = plus(*(scale(v, zonal(d, j, 1)) for j, v in enumerate(r)))
        sign(scale(-1, f), -1, u, True)
        assert all(at(f, k) < 0 for k in pts)
        assert min(r) >= 0 and sum(r) < r[0] * m
        print("Count below", m)


def third():
    A, B, C = json.loads(Path(__file__).with_name("third.json").read_text())
    assert len(A) == len(B) == 8 and len(C) == 15 and min(C[1:]) > 0
    assert all(A[j] * C[2 * j] >= B[j] ** 2 for j in range(1, 8))
    f = plus(*(scale(t, zonal(16, 2 * j, 4)) for j, t in enumerate(A)))
    g = plus(*(scale(t, zonal(16, 2 * j, 32, True)) for j, t in enumerate(B)))
    h = plus(*(scale(t, zonal(16, j, 8)) for j, t in enumerate(C)))
    assert max(at(f, i) for i in [0, 1, 2]) < 0
    sign(scale(-1, g), -1, 1, True)
    assert at(g, 2) < 0 and at(g, 3) < 0
    sign(scale(-1, h), -8, 3, True)
    assert max(at(h, i) for i in [4, 5, 6]) < 0
    assert (A[0] + 2 * B[0] + C[0]) * 4260 * 20000 > 40000 * sum(A) + 4260 * sum(C)
    print("Third shell with no common contact below 20000")


if __name__ == "__main__":
    shell()
    cap()
    third()
