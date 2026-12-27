"""Separate verification of the 32-exception estimates, standard library only."""

import json, sys
from fractions import Fraction as R
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "segments"))
from local_cross import rows, solve, at, zonal, scale, sign, plus, base
from cross import lin, invert, mul, bern


def values(s):
    return [list(map(R, line.split())) for line in s.strip().splitlines()]


# X, rho, A, B, V, H
cuts = values("""
3.18 6.711 2.57 1 2.727 .6
3.20 6.737 2.53 .98 2.626 1.3
3.25 6.802 2.45 .95 2.463 4.4
3.32 6.901 2.34 .90 2.225 14.2
3.40 7.025 2.20 .84 1.955 37.8
3.47 7.143 2.06 .78 1.709 75.6
3.50 7.197 2.00 .75 1.600 98.1
3.55 7.291 1.90 .70 1.430 146
3.60 7.390 1.79 .66 1.287 212
3.65 7.495 1.68 .61 1.137 290
3.80 7.844 1.27 .43 .691 490
""")
costs = values("""
3.20 -.89 36.88 2.434 .391 .0146
3.25 -.90 33.65 2.6 .384 .016
3.32 -.96 92.32 1.945 .348 .0151
3.47 -1.30 258.61 1.731 .310 .0155
3.60 -2.14 591.59 1.760 .294 .0153
4.00 -2.70 784.16 3.427 .426 .0059
""")
small = values("""
3.20 .163000 0 3.26 0
3.18 .019830 .03743 1.35863 4.54469
3.18 .007290 .06826 1.00929 5.25801
""")
W0 = lin([-2, -1, 0, 0, 1, 2])
odd = lin([-2, -1, 0, 1, 2])


def shell(params, directory=here, original=False):
    X, Q, S, W, p, z = params
    path = (
        here.parent / "segments/joint.json"
        if original or X == R("3.25")
        else directory / f"cert{int(X * 100)}.json"
    )
    q, s, f4, poly = shell_block(json.loads(path.read_text()))
    assert f4 > -W and q < Q and s < S
    poly = plus(scale(-1, poly), scale(-p / 360, W0))
    sign(poly, -X, -2)
    sign(plus(poly, [z]), -2, -1, True)
    print("Both shell prices checked through", X)
    return poly


def shell_block(data, cutoff=R(49, 10)):
    """Reconstruct and check a two-shell table, returning its contact polynomial."""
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
    assert cutoff > 0 and cutoff**2 > 24
    for a, b in [(-cutoff, -3), (-3, -2), (-2, -1), (-1, 0)]:
        sign(scale(-1, g), a, b)
    f, g, h = M
    f4 = sum(f[::2]) - sum(f[1::2])
    q = 2 * (4320 * f[0] + 61440 * g[0]) - sum(f) - f4
    s = (
        4320 * (sum(f) + f4)
        + 61440 * sum(h)
        - (4320**2 * f[0] + 2 * 4320 * 61440 * g[0] + 61440**2 * h[0])
    )
    return q, s, f4, plus(*(scale(u, b) for u, b in zip(f, base[0])))


def charges():
    r = scale(R(3, 172), mul([3, 1], [40, 1], odd))
    v = scale(R(".75"), mul([R("2.83"), 1], odd))
    c = invert(16, r, 4)
    t = invert(16, v, 4)
    assert c[::2] == t[::2] and min(c) > 0 and min(t) > 0 and c[0] == 1
    sign(plus([R("3.4")], scale(-1, r)), -2, -1, True)
    sign(plus([R("3.34")], scale(-1, v)), -2, -1, True)
    for X, u, *_ in cuts:
        assert (
            32 * R("3.34") + 270 * R("5.66") + 6 * at(odd, X) / (X + R("2.828")) <= 270 * u < 2160
        )
    assert 32 * R("3.34") < R(".396") * 270
    for X, c, u, v, y in small:
        assert min(c, u, v, y) >= 0
        q = plus(
            [c],
            scale(-R(1, 360), W0),
            *(scale(-b, zonal(16, j, 4)) for j, b in zip([1, 3, 5], [u, v, y])),
        )
        sign(q, -X, -1, True)
        assert all(at(q, i) >= 0 for i in [0, 1, 2])
    print("Small-set bounds and charges verified")


def height():
    b = invert(16, scale(R(".75"), mul([R("2.83"), 1], odd)), 4)
    assert min(b) > 0 and b[0] == 1
    assert R("2.828") ** 2 < 8 < R("2.83") ** 2
    n = 3950
    f = mul(lin([0, -2, -R(".815"), -R(".815")]), [1, -R(".36")], [1, -R(".56")])
    sign(plus([3], scale(-1, f)), 0, 2, True)
    v = invert(16, f, 2)
    lo = n * v[0] - 198
    assert lo > 0 and lo * lo > 490 * n * sum(t * t / w for t, w in zip(v[1:], b[1:]))
    assert 490 > 370 + 32 * R("3.34")
    for x, _, u, z, V, limit in cuts:
        r = 8 - 2 * x
        assert 4 * r <= u**2 and 4 * r < 9 and r < 2
        f = lin([0, 1, 2, -u, -z, -z])
        sign(plus([V], scale(-1, f)), 0, 1, True)

        # Interpolate the squared residual and mean directly in the variable sqrt(r).
        # The mean has degree twelve, and the squared residual has degree 24.
        def fit(d, t):
            xx = [R(i, 7) for i in range(-d // 2, d // 2 + 1)]

            def val(a):
                q = invert(16, [c * a**j for j, c in enumerate(f)], 2)
                mu = q[0] * n - 2 * at(f, a * a / 2) - m * V
                if t:
                    return mu**2 - cost * n * sum(j * j / k for j, k in zip(q[1:], b[1:]))
                return mu

            p = solve([[a**j for j in range(d + 1)] + [val(a)] for a in xx])
            assert not any(p[1::2])
            sign(p[::2], R(".25"), r, True)

        for m, cost in [(64, limit)] + ([(28, R("1.1"))] if x == R("3.18") else []):
            fit(12, False)
            fit(24, True)
    print("Height bounds verified from interpolated residuals")


def projections():
    col = json.loads((here.parent / "paired/count.json").read_text())
    Z = [zonal(16, 2 * j, 32, True) for j in range(7)]

    def f(t):
        v = t * t
        return at(W0, t) * (v - 9) * (100000 - 4725 * v + 71 * v * v)

    assert 4 * 7100000 > 4725**2
    g = solve([[at(z, t) for z in Z] + [f(t)] for t in range(7)])
    assert 165 * g[0] > f(4) > 0
    A = [10000 * x * x / y / g[0] ** 2 for x, y in zip(g[1:], col[2:13:2])]
    F = [[at(zonal(16, j, 4), i) for i in [0, 1, 2]] for j in range(0, 13, 2)]
    # For given n there are three vertices in the space of the first three even moments.
    for n in [2720, 4320]:
        for omit in [1, 2, 3]:
            sol = solve(
                [r + [R(n - 2 if k == 0 else -2)] for k, r in enumerate(F[:4]) if k != omit]
            )
            v = [2 + sum(a * b for a, b in zip(row, sol)) for row in F[1:]]
            assert v[omit - 1] >= 0 and sum(a * b for a, b in zip(v, A)) < 2501 - R(".566") * n
    bounds = [2160, 1524, 1080, 765, 540, 378, 262, 179, 120, 63, 36, 21, 12, 6, 3, 1, 0]
    for n in range(2720, 4321):
        for h, a in enumerate(bounds):
            assert (a - intercept(4320 - n)) * n**2 <= 2160 * max(0, n - 330 * h) ** 2
    print("Third-shell estimate verified at the moment vertices")

    z = mul([3, 1], odd)
    sign(plus([R("5.1")], scale(-1, z)), -2, -1, True)
    p = invert(15, z, 4)
    assert min(p) >= 0 and 2 * sum(p[::2]) + R("5.1") * 32 < 3140 * p[0]
    data = json.loads((here.parent / "segments/caps.json").read_text())[1]
    a = list(map(R, ["-1.513", "-10.352", "-.323", "16.337", "2.593", "-11.228", "-.249"]))
    P = plus(*(scale(u, zonal(15, j, 15, True)) for j, u in enumerate(a, 1)))
    sign(plus(P, [-R(".999")]), -2, 0, True)
    cost = sum(u * u * (15 if j % 2 else 1) / t for j, (u, t) in enumerate(zip(a, data[1:]), 1))
    assert (sum(data) - 1930 * 10000) * cost < 1930 * R(".999") ** 2
    print("Two hemisphere counts verified")


def intercept(d):
    return next(y for u, y in [(80, 6), (400, 12), (800, 30), (1200, 75), (1600, 142)] if d <= u)


def endpoint():
    table = json.loads((here.parent / "wide/lines.json").read_text())
    assert table["n"] == 16 and table["denom"] == 10**12
    t = table["rows"]
    for i in range(32):
        s = 10 + R(i, 16)
        p = [R(24000000000)]
        for k in range(4):
            q = mul([t[i][k], 16 * (t[i + 1][k] - t[i][k])], *([[s, 1]] * (2 * k)))
            p = plus(p, scale(R(-1, 64**k), q))
        assert min(bern(p, 0, R(1, 16))) > 0
    lam = 1 + R(1, 10**13)
    fixed = (
        2 * (240 * 32 + 42 * 4320 + 50 * 132000) * 100 + 3 * 290 * 1210000 + 5 * 55 * 66 * 41 * 1000
    )
    assert lam * (R(fixed, 4320 * 10**6) + R(215 + 500 + 11 + 410 + 380, 2000)) < R("1.49")
    assert R(".00031") * lam * 3140 * (1930 + 30 + 32) / 2160 < R(".90")
    assert R(220000 + 55 * 41, 100 * 4320) < R(".52")
    print("End contributions verified")


def totals():
    def marks(d):
        n = 4320 - d
        if d > 1600:
            return 1210000 * R(".00031") * n / 4320
        return (R(intercept(d), 2160) + R(2501, n) - R(".566")) * R(".00031") * 1210000

    J = [marks(z) for z in range(4321)]
    assert min(b - a for a, b in zip(J, J[1:])) > -R(".09")
    assert all(w - R(".6") - 8 * max(0, p - R(".375")) > R(".09") for X, q, s, w, p, z in costs)
    count = 0
    largest = R(0)
    for i, (X, rho, *_) in enumerate(cuts + [[4, R("8.396")]]):
        h = cuts[i - 1][-1] if 0 < i < len(cuts) else 0
        for t in range(370 if X == 4 else 1, 4321 if X == 4 else 370):
            n = 4320 - t
            hi = n
            if t < h:
                continue
            if X < 4:
                hi = min(hi, ((8 + rho) * t) // (8 - rho), ((t - h) * n) // (2160 - 270 * rho))
            hi -= (hi + t) % 2
            if hi < 0:
                continue
            for u in range(t % 2, hi + 1, 2) if t <= 5 else [hi]:
                d = t + u
                lo = R(8 * u * (u - t), d)
                up = rho * u
                if t <= 5:
                    if X == R("3.2") and u <= 30 and (t - R("1.1")) * n < 270 * (8 - rho) * u:
                        continue
                    for y, c, a, b, g in small:
                        if X <= y:
                            up = min(up, u * (c * (u - 1) + a + b + g))
                if lo > up:
                    continue
                m = min(32, max(0, u - 1))
                if t == 1:
                    assert u == 1
                    bill = R("13.2")
                else:
                    bill = min(
                        s
                        + q * t
                        + R(".006") * t * t
                        + w * u
                        + z * u * m
                        + (R(".375") - p) * (lo if p > R(".375") else up)
                        for y, q, s, w, p, z in costs
                        if y >= X
                    )
                # The 0.375 E term was included with the shell bill.
                loss = (
                    bill
                    + R(".53") * t
                    + R("2.4") * u
                    + J[d]
                    + (6 * (n * t - 2160 * u) + R(".62") * (n * t + R("3.4") * m * u)) / 4320
                )
                assert loss < t * (R(368, 9) + R(".21")), (t, u, X, loss / t)
                count += 1
                largest = max(largest, loss / t)
    print(count, "small cases and upper endpoints passed. Maximum ratio", largest)


if __name__ == "__main__":
    charges()
    for r in costs:
        shell(r)
    height()
    projections()
    endpoint()
    totals()
