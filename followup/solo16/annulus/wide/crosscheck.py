"""Separate checks using the standard library and polynomial identities."""

import json, sys
from pathlib import Path
from fractions import Fraction as R


here = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(here / "segments"))
from local_cross import rows, solve, at, zonal, scale, sign, plus, base
from cross import lin, invert, mul


# Upper limit, lower price and upper mass coefficient.
caps = [
    (R(t), R(p), R(y))
    for t, p, y in [
        ("3.15", ".41", "6.28"),
        ("3.2", ".396", "6.341"),
        ("3.4", ".35", "6.63"),
        ("3.55", ".32", "6.9"),
        ("3.7", ".30", "7.21"),
        ("4", ".30", "8"),
    ]
]
levels = list(map(R, ["0", ".6", "2.6", "46", "175", "400"]))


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
    #
    assert at(f, -4) > -R("2.60")
    w = lin([-2, -1, 0, 0, 1, 2])
    for t, p, y in caps:
        sign(plus(scale(-1, f), scale(-p / 360, w)), -t, -2)
        if t < 4:
            assert R("5.66") + at(w, t) / (45 * t * (t + R("2.828"))) <= y
    v = plus([R(".163")], scale(-R("3.26"), zonal(16, 3, 4)), scale(-R(1, 360), w))
    sign(v, -R("3.2"), -2, True)
    assert min(at(v, t) for t in range(-2, 3)) >= 0
    print("All contact-price comparisons verified")


def height():
    odd = lin([-2, -1, 0, 1, 2])
    assert min(invert(16, odd, 4)) >= 0
    b = invert(16, scale(R(3, 4), mul(odd, [R("2.83"), 1])), 4)
    assert min(b) > 0 and b[0] == 1
    assert R("2.828") ** 2 < 8 < R("2.83") ** 2
    n = 3920
    f = lin([0, -2, -1, -1])
    v = invert(16, f, 2)
    lo = n * v[0] - 2 * at(f, R(1, 4))
    assert lo > 0 and lo * lo > 400 * n * sum(t * t / w for t, w in zip(v[1:], b[1:]))
    for (x, _, _), cost, (u, z) in zip(
        caps,
        levels[1:],
        [("2.61", "1.01"), ("2.53", ".99"), ("2.2", ".88"), ("1.9", ".77"), ("1.55", ".63")],
    ):
        r = 8 - 2 * x
        assert 4 * r < min(9, R(u) ** 2)
        f = lin([0, 1, 2, -R(u), -R(z), -R(z)])

        # Interpolate the squared residual and mean directly in the variable sqrt(r).
        # The mean has degree twelve, and the squared residual has degree 24.
        def fit(d, t):
            xx = [R(i, 7) for i in range(-d // 2, d // 2 + 1)]

            def val(a):
                q = invert(16, [c * a**j for j, c in enumerate(f)], 2)
                mu = q[0] * n - 2 * at(f, a * a / 2)
                if t:
                    return mu**2 - cost * n * sum(j * j / k for j, k in zip(q[1:], b[1:]))
                return mu

            p = solve([[a**j for j in range(d + 1)] + [val(a)] for a in xx])
            assert not any(p[1::2])
            sign(p[::2], R(".25"), r, True)

        fit(12, False)
        fit(24, True)
    print("Short-sum moment estimates verified by interpolation")


def total():
    lam = 1 + R(1, 10**13)
    assert R(220000 + 55 * 41, 100 * 4320) < R(".52")
    fixed = 2 * (42 * 4320 + 50 * 132000) * 100 + 3 * 290 * 1210000 + 5 * 55 * 66 * 41 * 1000
    assert lam * (R(fixed, 4320 * 10**6) + R(215 + 500 + 11 + 410 + 380, 2000)) < R("1.49")
    assert R(".00031") * lam * 3050 * (2300 + 408) / 2160 < R("1.19")

    def marks(d):
        m = 4320 - d
        if d > 800:
            return 1210000 * R(".00031") * m / 4320
        base = 6 if d <= 80 else 12 if d <= 400 else 36
        return (base + R(".139") * (R(42717400, m) - 9199)) * R(".00031") * 1210000 / 2160

    J = [marks(z) for z in range(4321)]
    assert min(b - a for a, b in zip(J, J[1:])) > -R(".09")
    tests = 0
    for i, ((x, p, y), h) in enumerate(zip(caps, levels)):
        for t in range(400 if i == 5 else 1, 4321 if i == 5 else 400):
            n = 4320 - t
            # At large deficits, omit the lower bound on E and take the largest U only.
            hi = n
            if t < h:
                continue
            if i < 5:
                hi = min(hi, ((8 + y) * t) // (8 - y), ((t - h) * n) // (2160 - 270 * y))
            hi -= (hi + t) % 2
            if hi < 0:
                continue
            for u in range(t % 2, hi + 1, 2) if t < 4 else [hi]:
                d = t + u
                if t == 1 and u != 1:
                    continue
                l = R(8 * u * max(u - t, 0), d) if t < 4 else 0
                if x <= R("3.2") and l > R(".163") * (u + 19) * u:
                    continue
                b = R(".375") - p
                loss = (
                    R("13.2")
                    if t == 1
                    else R("33.65") - R(".9") * t + R(".006") * t * t + R("2.6") * u
                )
                loss += R("6.62") * n * t / 4320 + R(".53") * t - R(".32") * u + J[d]
                loss += b * (l if b < 0 else y * u)
                assert loss < t * (R(368, 9) + R(".21")), (t, u, x, loss / t)
                tests += 1
    print(tests, "small cases or upper endpoints checked for margin 1/2")


if __name__ == "__main__":
    shell()
    height()
    total()
