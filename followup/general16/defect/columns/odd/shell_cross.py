"""Alternative shell calculations from finite harmonic sums and inhomogeneous linear equations."""

import json, sys
from pathlib import Path


sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "solo16/annulus/six"))
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "solo16/annulus/segments"))
from local_cross import rows
from cross import R, base, plus, scale, solve, at, sign, zonal


def shell(small=False):
    path = (
        Path(__file__).resolve().parents[4] / "solo16/annulus/segments/joint.json"
        if small
        else Path(__file__).with_name("shell.json")
    )
    data = json.loads(path.read_text())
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
    assert f4 > -(R(13, 5) if small else R(404, 1000))
    q = 2 * (4320 * f[0] + 61440 * g[0]) - sum(f) - f4
    s = (
        4320 * (sum(f) + f4)
        + 61440 * sum(h)
        - (4320**2 * f[0] + 2 * 4320 * 61440 * g[0] + 61440**2 * h[0])
    )
    if small:
        assert q < R("-.90") and s < R("33.65")
        table = [19399, -133013, -454608, -1047568]
    else:
        assert q < R(1931, 1000) and s < 125
        table = [16731, -92319, -258290, -390345]
    print("Both tangent coefficients, the opposite cost and the constant-block shift passed")

    poly = plus(*(scale(u, p) for u, p in zip(f, base[0], strict=True)))
    prices = []
    for z, b in zip([3, 5, 6, 7], table, strict=True):
        price = at(poly, -R(z, 2)) * 10**6
        prices.append(1 + price.numerator // price.denominator)
        assert price < b
    print("Rounded up to millionths", prices)


if __name__ == "__main__":
    assert __debug__
    shell()
    shell(True)
