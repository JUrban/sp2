"""Separate checks using the standard library and polynomial identities."""

import json, sys
from pathlib import Path
from fractions import Fraction as R


here = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(here / "segments"))
from local_cross import rows, solve, at, zonal, scale, sign, plus, base
from cross import lin, invert, mul, bern


def shell():
    data = json.loads((here / "segments/joint.json").read_text())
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
    f = plus(*(scale(u, p) for u, p in zip(M[0], base[0])))
    g = lin([-2, -1, 0, 0, 1, 2])
    sign(plus(scale(-1, f), scale(R(-1, 800), g)), -3, -2)
    assert at(f, -4) > -R(13, 5)
    odd = lin([-2, -1, 0, 1, 2])
    assert min(invert(16, odd, 4)) >= 0
    p = invert(15, mul([3, 1], odd), 4)
    assert min(p) >= 0 and 2 * sum(p[::2]) < 3050 * p[0]
    for j, c, d in [(1, 2, 5), (3, 8, 65)]:
        adj = 4 if j == 1 else 160
        test = plus([R(c)], scale(-adj, zonal(16, j, 4)), scale(R(-d, 360), g))
        sign(test, -3, -2)
        assert all(at(test, q) >= 0 for q in range(-2, 3))
    print("New signs and counts verified")


def caps():
    b = [2160, 1524, 1080, 765, 540, 378, 262, 179, 120, 63, 36, 21, 12, 6, 3, 1, 0]
    for h in range(15):
        k = 16 - h
        if k == 2:
            # Weighted angular mean of cos^2 and cos^4 on the circle, direct expansion.
            p = [64, 0, 96, 0, 32]
        else:
            p = invert(k, lin([-2, 0, 0, 2] if k <= 8 else [-2, -1, 0, 0, 1, 2]), 4)
        assert p[0] > 0 and min(p) >= 0 and sum(p) // p[0] == b[h], (k, p)
    for n in range(3520, 4320, 2):
        intercept = 6 if n >= 4240 else 12 if n >= 3920 else 36
        for h, a in enumerate(b):
            t = max(0, 624 * n - 5 * 40320 * h)
            assert (5 * n) ** 2 * 1000 * (a - intercept) <= 139 * t * t
    print("Dimension-dependent bounds verified")


def third():
    # Bound the two extreme values of the affine function of n' by
    # optimizing angular moments over all three vertices.
    data = json.loads((here / "paired/count.json").read_text())
    Z = [zonal(16, 2 * j, 32, True) for j in range(5)]
    G = solve([[at(f, i) for f in Z] + [R(20160 if i == 4 else 0)] for i in range(5)])
    assert G[0] > R("124.8")
    A = [10000 * x * x / y for x, y in zip(G[1:], data[2:9:2])]
    F = [[at(zonal(16, j, 4), i) for i in [0, 1, 2]] for j in [0, 2, 4, 6, 8]]
    for n in [3520, 4320]:
        for omit in [1, 2, 3]:
            sol = solve(
                [r + [R(n - 2 if k == 0 else -2)] for k, r in enumerate(F[:4]) if k != omit]
            )
            v = [2 + sum(a * b for a, b in zip(row, sol)) for row in F[1:]]
            assert v[omit - 1] >= 0 and sum(a * b for a, b in zip(v, A)) < 42717400 - 9199 * n
    print("Variance checked on the affine range by vertices")


def endpoint():
    table = json.loads((here / "paired/lines.json").read_text())
    assert table["n"] == 16 and table["denom"] == 10**12
    t = table["rows"]
    for i in range(32, 96):
        s = 10 + R(i, 16)
        p = [R(7200000000)]
        for k in range(4):
            q = mul([t[i][k], 16 * (t[i + 1][k] - t[i][k])], *([[s, 1]] * (2 * k)))
            p = plus(p, scale(R(-1, 64**k), q))
        assert min(bern(p, 0, R(1, 16))) > 0
    # Charges before division by 4320, in hundred-thousandths.
    a = 2 * 720 * 4320 + 2 * 1300 * 132000 + 3 * 42 * 1210000
    b = 2160 * (3 * 48000 + 5000 + 186000 + 18000)
    c = 5 * 55 * 66 * 41 * 100
    lam = 1 + R(1, 10**13)
    assert (a + b + c) * lam < 4320 * 310000
    assert 31 * 3050 * (408 + 2300) * lam < 2160 * 119000
    assert 280000 + 55 * 41 < 66 * 4320
    print("Truncated and unpaired contributions checked")


def account():
    # Fixed d, vary delta. Use the smaller of the exact trivial and variance estimates
    # only in the ranges specified in the text.
    def cost(d, s):
        u = d - s
        e = R(8 * u * max(0, u - s), d)
        if s == 1:
            L = R("13.2")
        else:
            L = R(33650 - 900 * s + 6 * s * s + 2600 * u, 1000) - R(9, 20) * e
        A = (4320 - s) * s
        B = A - 2160 * u + 270 * e
        J = (6 * B + R(".62") * (A - 452 * u)) / 4320
        return L + R(429 * u + 67 * s, 100) + J - (R(368, 9) + R("0.21")) * s

    def price(d):
        n = 4320 - d
        m = R(n, 2)
        if d <= 800:
            q = 6 if d <= 80 else 12 if d <= 400 else 36
            m = q + R(139, 1000) * (R(42717400, n) - 9199)
        return R(31 * 1210000, 2160 * 10**5) * m

    def feasible(d, s):
        u = d - s
        if not u:
            return True
        p = R(16 * u, d) - 8
        return p <= min(6, R(2 * u + 2, 5), R(8 * u + 152, 65))

    # Past delta=4 we can ignore the two small-set bounds.
    # Check endpoints and any interior maximum via first differences.
    tests = 0
    for d in range(2, 4321, 2):
        m = price(d)
        for t in range(1, min(d, 4) + 1):
            if feasible(d, t):
                if t == 1:
                    assert d == 2
                assert cost(d, t) + m < 0
                tests += 1
        for left, right in [(max(5, (d + 7) // 8), d // 2), (max(5, d // 2), d)]:
            if right < left:
                continue
            f = lambda j: cost(d, j) + m
            if left < right:
                # The first difference is affine on each piece.
                if f(right) >= f(right - 1):
                    assert f(left + 1) - f(left) <= f(right) - f(right - 1)
                    assert f(right) < 0
                else:
                    assert f(left + 1) < f(left)
            assert f(left) < 0
            tests += 1
    print(tests, "endpoint or small-deficit inequalities passed at margin 1/2")


if __name__ == "__main__":
    shell()
    caps()
    third()
    endpoint()
    account()
