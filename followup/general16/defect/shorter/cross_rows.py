"""Independent check by interpolation at rational grids. Python standard library."""

import sys, json
from itertools import combinations_with_replacement
from math import comb
from fractions import Fraction as R
from functools import cache
from pathlib import Path
from plane import home, table

sys.path.insert(0, str(home.parents[1] / "cone"))
from second import pos, integers, convert, bivariate, split, line, square, dot
from estimate_cross import star, new, perp, D, plus, scale, at, zonal, J, where

types = [-2, -1, 0, 1, "L", "H"]
c = R("1.8")


def base_terms():
    assert len(J) == 4321
    assert max(J[d] / d + R(".0002135") * R(".02") * 4320 for d in range(80, 4321)) < R(".18")
    for d in range(421):
        assert R(".006") * d + R(".53") + R(".18") - R(".65") + (4320 - d) * (
            R("6.62") / 4320 + R(".0079625")
        ) < R("41.098")
    out = []
    for j, path in enumerate([where / "combined.json", where.parent / "segments/joint.json"]):
        q, s, neg, f = D.shell_block(json.loads(path.read_text()), R("4.89898"))
        assert q < [R("-.65"), R("-.90")][j] and s < [625, R("33.65")][j]
        assert -neg < [R("1.087"), R("2.6")][j]
        out.append(
            plus(
                f,
                scale(R("6") / 4320 * R("0.75"), D.W0),
                scale(R(".62") / 4320, new),
                scale(-R(".0002135"), perp),
            )
        )
    return out + [[R(0)]]


def rank_ok(V, M):
    p = max(0, (3901 - V) // 2)
    if M >= 45:
        return True
    b = [0, 1] + [
        int(R(2880) / (R(4096 * 15, j * (j + 2) * (j + 4)) - R(1280 * 3, j * (j + 2)) + R(64, j)))
        for j in range(2, 17)
    ]
    # For rank r the sum of determinants is at most (4p/16)^r 16!/(16-r)!.
    n = 1
    volume = R(1)
    for r in range(1, 17):
        if p <= b[r - 1]:
            break
        n *= p - b[r - 1]
        volume *= R(p, 4) * (17 - r)
        if R(5) ** (M + 1 - 2 * (16 - r)) * n > 4 ** (16 - r) * volume:
            return True
    return False


@cache
def zonals(t, u, v, l):
    b = -(4 * v + t * u) / 10
    q = (16 - t * t) * (16 - u * u) / 100
    a = [R(1), b]
    for j in range(1, l):
        a.append(((2 * j + 13) * b * a[-1] - j * q * a[-2]) / (j + 13))
    return a


def points(part, d, X):
    if type(part) == int:
        return [(part, R(part))]
    lo, hi = (c, R(2)) if part == "L" else (R(2), X)
    return [(part, lo + (hi - lo) * i / d) for i in range(d + 1)]


def stop(vals, a, b, t, u, level=0):
    # For fixed discrete t,u and v>=1.8 the determinant decreases as v grows.
    if 64 - 4 * (a * a + t * t + u * u) - 2 * a * t * u < 0:
        return
    if max(vals) < 0:
        return
    assert level < 36 and vals[0] < 0
    f, g = split(vals)
    stop(f, a, (a + b) / 2, t, u, level + 1)
    stop(g, (a + b) / 2, b, t, u, level + 1)


def check(row, p):
    z, H, lo, hi, M, mode, k, l, b, _, _ = row["parameters"]
    assert 1 <= lo <= hi <= 4320 and mode in (0, 1, 2) and H >= 0 and 1 <= b <= k
    assert rank_ok(hi, M)
    X = R(z, 100)
    scale0 = row["denominator"]
    assert scale0 > 0

    def vec(x):
        return [R(v, scale0) for v in x]

    h, a, theta = map(vec, (row["h"], row["lam"], row["theta"]))
    assert len(h) == 3 and len(a) == 8 and len(theta) == 2 and min(h + a + theta) >= 0
    mat = [list(map(vec, A)) for A in row["matrices"]]
    assert len(mat) == l + 1
    for j, A in enumerate(mat):
        assert len(A) == k + b + 5 + (j == 0)
        pos(A)
    m = mat[0][0][0]
    lin = mat[0][0][1:]
    mat[0] = [u[1:] for u in mat[0][1:]]

    def cheb(t, n):
        return [
            sum(comb(j, 2 * i) * t ** (j - 2 * i) * (t * t - 1) ** i for i in range(j // 2 + 1))
            for j in range(n)
        ]

    @cache
    def features(x):
        typ, t = x
        v = [R(0)] * (k + b + 5)
        if typ in ("L", "H"):
            v[: k + 1] = cheb(1 - 2 * (X - t) / (X - c), k + 1)
            if typ == "L":
                v[k + 1 : k + 1 + b] = cheb(1 - 2 * (2 - t) / (2 - c), b)
        else:
            v[k + 1 + b + types.index(typ)] = R(".4") if typ == -2 else R(".16")
        return v

    @cache
    def weight(x):
        return [[dot(u, features(x)) for u in W] for W in mat]

    @cache
    def products(x, y):
        return [dot(row, features(y)) for row in weight(x)]

    def val(x, y, w):
        return dot(zonals(x[1], y[1], w, l), products(x, y))

    def extra(a, b, v):
        if a != "L" and b != "L":
            return 0
        if a == b:
            r, s = [
                (".00569", ".0039"),
                (".0001", ".000068"),
                (".000002", ".0000034"),
                ("1e-8", "1e-8"),
            ][min(3, types.index(v))]
        elif a == "H" or b == "H":
            r, s = [(".00053", ".00032"), ("3e-8", "3e-9"), ("1e-9", "1e-9")][
                min(2, types.index(v))
            ]
        else:
            return 0
        return theta[0] * R(r) + theta[1] * R(s)

    n = k + l
    count = 0
    for q, r, s in combinations_with_replacement(types, 3):
        dim = sum(type(t) != int for t in (q, r, s))
        X1 = 6 - 2 * c if dim == 3 else X
        A, B, C = [points(t, n, X1) for t in (q, r, s)]
        price = extra(q, r, s) + extra(r, s, q) + extra(s, q, r)

        def f(x, y, z):
            return val(x, y, z[1]) + val(x, z, y[1]) + val(y, z, x[1]) + price

        if dim == 0:
            assert f(A[0], B[0], C[0]) < 0
        elif dim == 1:
            stop(convert(integers([[f(A[0], B[0], z) for z in C]])[0]), C[0][1], C[-1][1], q, r)
        elif dim == 2:
            arr = integers([[f(A[0], y, z) for z in C] for y in B])
            # bivariate() returns the transpose of the usual coefficient matrix.
            count += square(bivariate(arr), C[0][1], C[-1][1], B[0][1], B[-1][1], q)
        else:
            arr = integers([[f(x, y, z) for y in B for z in C] for x in A])
            for coef in zip(*map(convert, zip(*arr))):
                assert (
                    max(
                        map(
                            max,
                            bivariate([coef[i : i + n + 1] for i in range(0, len(coef), n + 1)]),
                        )
                    )
                    < 0
                )
    base = plus(
        scale(h[0], star),
        scale(h[1] * R(".75"), D.W0),
        scale(h[2], new),
        [-a[0]],
        *(scale(hh, zonal(16, j, 4)) for j, hh in enumerate(a) if j),
    )
    d = max(22, 2 * n)
    assert len(p) <= d + 1 and len(base) <= d + 1

    def diag(x):
        t = x[1]
        return (
            at(base, -t)
            + 2 * dot(lin, features(x))
            + val(x, x, R(-4))
            + (at(p, -t) if t > 1 else 0)
            - (sum(theta) if x[0] == "L" else 0)
        )

    for t in types:
        vs = integers([[diag(x) for x in points(t, d, X)]])[0]
        if len(vs) == 1:
            assert vs[0] < 0
        else:
            line(convert(vs))
    const = m + sum(a[1:]) - dot(h, [at(star, -4), R(2160), at(new, -4)])
    fixed = M * dot(theta, [3200, 4400]) - 3900 * h[0] * H
    if mode != 2:
        assert sum(h) <= R(".0079625")
        fixed += [R(625), R("33.65")][mode]
        const += (
            [R("1.087"), R("2.6")][mode]
            + R("1.189")
            + R(".18")
            + R(".0002135") * 1710
            - 3
            - R(".62") * at(new, -4) / 4320
        )
    else:
        assert sum(h) > 0
    gap = min(-const - (u - 1) * a[0] - fixed / u for u in range(lo, hi + 1))
    if mode == 2:
        gap /= sum(h)
    print(
        "Row",
        z,
        H,
        lo,
        hi,
        mode,
        "rectangles",
        count,
        "margin x 10000",
        int(gap * 10000),
        flush=True,
    )
    return gap


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    polynomials = base_terms()
    a = list(json.loads((home / "kernels.json").read_text()))
    assert all(1 <= r["parameters"][2] <= r["parameters"][3] <= 4320 for r in a)
    for row in a:
        mode = row["parameters"][5]
        value = check(row, polynomials[mode])
        assert value > (150 if mode == 2 else R("0.06"))
    # For every integer U, extend the covered X interval as far as
    # each price permits. Overlaps and unused extra certificates are allowed.
    for phase in (0, 1):
        for u in range(1 if phase else 80, 4321):
            t = 200
            for z, H in [(200, 0)] + table:
                if z > t:
                    break
                for item in a:
                    end, cost, lo, hi, M, mode, *_ = item["parameters"]
                    if lo <= u <= hi and (phase == (mode == 2)) and cost <= H:
                        t = max(t, end)
            assert t == 400
    print("All U intervals covered, independent replay passed")


if __name__ == "__main__":
    main()
