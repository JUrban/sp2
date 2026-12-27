"""Independent exact check using interpolation at rational grids. Standard library only."""

import json
from fractions import Fraction as R
from functools import cache
from math import comb, lcm
from height import home, table
from estimate_cross import star, new, perp, D, plus, scale, at, zonal, J, where


def pos(A):
    assert [list(u) for u in zip(*A)] == A
    while A:
        a = A[0][0]
        assert a > 0
        A = [[v - u[0] * b / a for b, v in zip(A[0][1:], u[1:])] for u in A[1:]]


def integers(rows):
    denominator = lcm(*(x.denominator for r in rows for x in r))
    return [[x.numerator * (denominator // x.denominator) for x in r] for r in rows]


@cache
def grid(n):
    # Positive multiple of inverse of the matrix of Bernstein basis values.
    A = [
        [R(comb(n, j) * i**j * (n - i) ** (n - j)) for j in range(n + 1)]
        + [R(i == j) for j in range(n + 1)]
        for i in range(n + 1)
    ]
    for i in range(n + 1):
        a = A[i][i]
        A[i] = [x / a for x in A[i]]
        for j in range(n + 1):
            if j != i:
                A[j] = [y - A[j][i] * x for x, y in zip(A[i], A[j])]
    return integers([r[n + 1 :] for r in A])


def dot(u, v):
    return sum(a * b for a, b in zip(u, v, strict=True))


def convert(v):
    return [dot(row, v) for row in grid(len(v) - 1)]


def bivariate(rows):
    return [convert(col) for col in zip(*map(convert, rows))]


def split(row):
    # de Casteljau with common scaling by a power of two.
    x = []
    y = []
    while row:
        x.append(row[0] << (len(row) - 1))
        y.append(row[-1] << (len(row) - 1))
        row = [a + b for a, b in zip(row, row[1:])]
    return x, y[::-1]


def line(v, depth=0):
    if max(v) < 0:
        return 1
    assert depth < 20 and v[0] < 0 and v[-1] < 0
    return sum(line(w, depth + 1) for w in split(v))


def square(B, l, r, a, b, v, depth=0):
    if (l + a) ** 2 > 32 - 8 * v:
        return 0
    if max(map(max, B)) < 0:
        return 1
    assert depth < 24 and B[0][0] < 0
    count = 0
    for A, x, y in zip(zip(*map(split, B)), (a, (a + b) / 2), ((a + b) / 2, b)):
        count += square(list(zip(*A)), x, y, l, r, v, depth + 1)
    return count


def polynomials():
    data = []
    for i, path in enumerate([where / "combined.json", where.parent / "segments/joint.json"]):
        q, s, neg, f = D.shell_block(json.loads(path.read_text()), R("4.89898"))
        assert q < [R("-.65"), R("-.9")][i] and s < [625, R("33.65")][i]
        assert -neg < [R("1.087"), R("2.6")][i]
        data.append(
            plus(
                f,
                scale(R(".375") / 360, D.W0),
                scale(R(".62") / 4320, new),
                scale(R("-.0000386"), perp),
            )
        )
    return data + [[R(0)]]


def check(row, p):
    cut, Z, H, mode, k, L, d, tol, top = row["parameters"]
    c = R(cut, 1000)
    X = R(Z, 100)
    scale0 = row["denominator"]

    def to_r(t):
        return [R(z, scale0) for z in t]

    assert 4 <= k <= 5 and L == 4 and len(p) <= 23
    w = to_r(row["h"])
    a = to_r(row["lam"])
    assert len(w) == 3 and len(a) == 8 and min(w + a) >= 0
    mat = [list(map(to_r, A)) for A in row["matrices"]]
    assert len(mat) == L + 1
    for j, A in enumerate(mat):
        assert len(A) == k + 1 + (j == 0)
        pos(A)
    m = mat[0][0][0]
    lin = mat[0][0][1:]
    mat[0] = [u[1:] for u in mat[0][1:]]

    @cache
    def basis(t):
        z = 1 + 2 * (t - X) / (X - c)
        return [
            sum(comb(j, 2 * b) * z ** (j - 2 * b) * (z * z - 1) ** b for b in range(j // 2 + 1))
            for j in range(k + 1)
        ]

    @cache
    def project(t, j):
        return [dot(r, basis(t)) for r in mat[j]]

    @cache
    def prod(t, u):
        return [dot(project(t, j), basis(u)) for j in range(L + 1)]

    def K(t, u, v):
        b = -(4 * v + t * u) / 10
        g = (16 - t * t) * (16 - u * u) / 100
        h = [R(1), b]
        for j in range(1, L):
            h.append(((2 * j + 13) * b * h[-1] - j * g * h[-2]) / (j + 13))
        return dot(h, prod(t, u))

    # Off-diagonal products. For each discrete third product interpolate on
    # the whole square and split only when a coefficient can still be positive.
    n = k + L
    xs = [c + (X - c) * i / n for i in range(n + 1)]
    cnt = 0
    for v in [-2, -1, 0, 1]:
        C = bivariate(integers([[K(t, u, v) for u in xs] for t in xs]))
        cnt += square(C, c, X, c, X, v)
    assert c < 6 - 2 * c < X
    zs = [c + (6 - 3 * c) * i / n for i in range(n + 1)]
    vs = [c + (6 - 3 * c) * i / L for i in range(L + 1)]
    ys = integers([[K(t, u, v) for t in zs for u in zs] for v in vs])
    for f in zip(*map(convert, zip(*ys))):
        assert max(map(max, bivariate([f[j : j + n + 1] for j in range(0, len(f), n + 1)]))) < 0

    # Diagonal condition.
    base = plus(
        p,
        scale(w[0], star),
        scale(w[1] * R(".75"), D.W0),
        scale(w[2], new),
        [-a[0]],
        *(scale(h, zonal(16, j, 4)) for j, h in enumerate(a) if j),
    )
    assert len(base) <= 23
    assert max(at(base, t) - at(p, t) for t in [-1, 0, 1, 2]) < 0

    def cost(t):
        return at(base, -t) + 2 * dot(lin, basis(t)) + K(t, t, R(-4))

    bounds = line(convert(integers([[cost(c + (X - c) * i / 22) for i in range(23)]])[0]))

    def intercept(u):
        return m + sum(a[1:]) + (u - 1) * a[0] - dot(w, [at(star, -4), R(2160), at(new, -4)])

    if mode == 2:
        assert sum(w) > 0
        value = (H * w[0] - intercept(top)) / sum(w)
        assert value > (60 if Z == 400 or top == 1100 else 4)
    else:
        assert sum(w) <= R(".00807")
        # Check every integer U in this range, taking n=3900 only in the
        # subtractive term from a marked pair.
        v = (
            [R("1.087"), R("2.6")][mode]
            + R(".756")
            + R(".0000386") * 1710
            - 3
            - R(".62") * at(new, -4) / 4320
        )
        s = [R(625), R("33.65")][mode]
        low, high = [(2300, 4320), (165, 2300)][mode]
        value = min((3900 * w[0] * H - s) / u - v - intercept(u) for u in range(low, high + 1))
        assert value > R(".03")
    print(
        "Row",
        mode,
        Z,
        "rectangles",
        cnt,
        "diagonal pieces",
        bounds,
        "margin in ten-thousandths",
        int(10000 * value),
        flush=True,
    )


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rows = json.loads((home / "kernels.json").read_text())
    p = polynomials()
    assert len(J) == 4321
    assert max(
        R(56, 310) * J[d] / d + R(".0000386") * R(".02") * 4320 for d in range(165, 4321)
    ) < R(".031")
    for d in range(420):
        assert R(".006") * d + R(".101") - R(".65") + (4320 - d) * (
            R("6.62") / 4320 + R(".00807")
        ) < R("41.098")
    expected = {
        (2, 4320): [1875, 400],
        (2, 1100): [1875, 365],
        (0, 2300): [1900, 400],
        (1, 2300): [1900, 400],
    }
    prices = {200: 0, **dict(table)}
    for (mode, top), (c, end) in expected.items():
        prev = 200
        for row in rows:
            cut, x, H, m, *_, u = row["parameters"]
            if (m, u) != (mode, top):
                continue
            assert prev < x and H <= prices[prev] and cut == c
            prev = x
            check(row, p[m])
        assert end == prev
    print("Independent check passed")


if __name__ == "__main__":
    main()
