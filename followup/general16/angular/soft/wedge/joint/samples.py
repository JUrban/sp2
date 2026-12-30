"""Independent exact samples, Lagrange interpolation, dyadic arrays."""

import sys
from math import comb, factorial, lcm, prod
from functools import cache
from pathlib import Path
import numpy as np
from gmpy2 import mpq as Q, mpz, lcm as lc

assert __debug__
c = Q(1, 3)


def schur(M):
    while M:
        a = M[0][0]
        assert a > 0
        M = [[t - row[0] * v / a for t, v in zip(row[1:], M[0][1:])] for row in M[1:]]


@cache
def coefficients(dim, d):
    return [
        [
            Q(
                (-1) ** j * factorial(k) * prod(dim - 2 + 2 * r for r in range(k - j)),
                (2**j) * factorial(j) * factorial(k - 2 * j) * prod(dim - 2 + r for r in range(k)),
            )
            for j in range(k // 2 + 1)
        ]
        for k in range(d + 1)
    ]


def zonal(t, dim, d, r=1):
    tp = [t**i for i in range(d + 1)]
    rp = [r**j for j in range(d // 2 + 1)]
    return [
        sum(a * tp[k - 2 * j] * rp[j] for j, a in enumerate(row))
        for k, row in enumerate(coefficients(dim, d))
    ]


def cosine(t, d):
    tp = [t**i for i in range(d + 1)]
    rp = [(t * t - 1) ** j for j in range(d // 2 + 1)]
    return [
        sum(comb(k, 2 * j) * tp[k - 2 * j] * rp[j] for j in range(k // 2 + 1)) for k in range(d + 1)
    ]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def model(filename):
    tokens = iter(Path(filename).read_text().split())
    pure = next(tokens) == "simple"

    def take():
        return int(next(tokens))

    N, d, l = take(), take(), take()
    if pure:
        nrows = take()
        f = d
        clip = 1
        H = 0
    else:
        p, f, clip = take(), take(), take()
        H = Q(take(), take())
        assert 0 < H <= Q(3, 5) and clip in (0, 1) and take() == 2
    den = take()
    assert den == 10**16

    def read():
        return Q(take(), den)

    v = [read() for _ in range(l if pure else f + 5)]
    hats = []
    if pure:
        assert min(v) >= 0
        for _ in range(nrows):
            m, i, k, j, g = map(int, [next(tokens) for _ in range(5)])
            assert 0 <= k <= 2 and j == 0
            hats.append((m, i, k, g))

    def matrix(n):
        U = [[read() for _ in range(n - i)] for i in range(n)]
        M = [[U[min(i, j)][abs(i - j)] for i in range(n)] for j in range(n)]
        schur(M)
        return M

    F = [matrix(r) for r in range(d + 1, 0, -1)]
    if not pure:
        B = [matrix(p + 1) for _ in range(l + 1)]
    assert not list(tokens)

    def upper(x, y):
        z = H * (x + y)
        return c + z * (4 + z) / 36

    cap = upper(Q(1), Q(1))

    @cache
    def U(t):
        R = c if clip else cap
        return cosine(2 * (min(t, R) + 1) / (1 + R) - 1, d)

    @cache
    def co(u, z):
        X, Y = U(u), U(z)
        return [dot(X, [dot(row, Y) for row in M]) for M in F]

    dilation = Q(2_000_001, 2_000_000) if pure and sys.argv[-1] == "extended" else Q(1)

    @cache
    def D(t):
        return sum(a * (1 - (dilation * t) ** 2) ** i for i, a in enumerate(co(t, t)))

    @cache
    def correction(t):
        if pure:
            return (D(t) + sum(v)) / (N - 1) + dot(v, zonal(dilation * t, 15, l)[1:])
        x = min(t, c)
        y = (t - x) / (cap - c)
        return -dot(v, cosine((3 * x + 1) / 2, f) + [y**j for j in range(1, 5)])

    @cache
    def triple(t, u, z):
        T, U, Z = dilation * t, dilation * u, dilation * z
        gram = (1 - U * U) * (1 - Z * Z) - (T - U * Z) ** 2
        ans = 0
        for a, b, e in [(t, u, z), (u, z, t), (z, t, u)]:
            X, Y, W = dilation * a, dilation * b, dilation * e
            ans += dot(co(b, e), zonal(X - Y * W, 14, d, (1 - Y * Y) * (1 - W * W)))
        if pure:
            ans *= Q(N - 2, N - 1)
        return ans + sum(map(correction, (t, u, z))), gram

    @cache
    def Bxy(x, y):
        def vec(z):
            return [comb(p, a) * z**a * (1 - z) ** (p - a) for a in range(p + 1)]

        return [dot(vec(x), [dot(vec(y), row) for row in M]) for M in B]

    @cache
    def pair(x, y, t):
        a, b = (1 - x) ** 2, (1 - y) ** 2
        val = -(N - a - b) * correction(t) + (a + b) * D(t) / 2 + dot(zonal(t, 15, l), Bxy(x, y))
        val += (a * sum(Bxy(x, x)) / (N - a) + b * sum(Bxy(y, y)) / (N - b)) / 2
        return val * (N - a) * (N - b), None

    def f0(j, x, y, z):
        if j < 4:
            t = sorted(
                c + (cap - c) * s if i < j else (4 * s / 3 - 1) for i, s in enumerate((x, y, z))
            )
            return triple(*t)
        x, y = sorted((x, y))
        t = c + z * (upper(x, y) - c) if j == 5 else 4 * z / 3 - 1
        return pair(x, y, t)

    if pure:
        boxes = [[max(l, 2 * d)] * 3]
    else:
        deg = max(2 * d, l)
        boxes = [[max(d, 4)] * j + [max(f, d)] * (3 - j) for j in range(4)]
        boxes.extend(
            [[max(2 * p + 2, 6)] * 2 + [max(deg, f)], [max(4 * d + 4, 2 * l + p + 4)] * 2 + [deg]]
        )
    return boxes, f0, hats, N


@cache
def transform(n):
    rows = [[0] * (n + 1) for i in range(n + 1)]
    unit = lcm(*(comb(n, j) for j in range(n + 1)))
    for k in range(n + 1):
        # t=s/(1+s), as in ../../whole/other.py
        a = [(-1) ** (n - k) * comb(n, k)]
        for j in range(n + 1):
            if k != j:
                a = [(n - j) * x - j * y for x, y in zip([0] + a, a + [0])]
        for j, v in enumerate(a):
            rows[j][k] = mpz(v * (unit // comb(n, j)))
    return np.array(rows, dtype=object), mpz(unit * factorial(n))


def controls(values, start):
    den = mpz(1)
    for a in values.flat:
        den = lc(den, a.denominator)
    u = np.array([a.numerator * (den // a.denominator) for a in values.flat], dtype=object).reshape(
        values.shape
    )
    for j, n in enumerate(values.shape):
        m, scale = transform(n - 1)
        den *= scale
        u = np.moveaxis(np.tensordot(m, u, axes=(1, j)), 0, j)
    p = max(map(abs, u.flat))
    while p << start >= den << 60:
        start -= 1
    return [-((-a << start) // den) for a in u.flat], start


def run(filename, j, out):
    dims, f, hats, N = model(filename)
    shape = tuple(i + 1 for i in dims[j])
    X = np.empty(shape, dtype=object)
    Y = np.empty_like(X)
    for v in np.ndindex(*shape):
        X[v], Y[v] = f(j, *(Q(i, n) for i, n in zip(v, dims[j])))
    a, s = controls(X, 56)
    with open(out, "w") as w:
        print(*shape, int(j < 4), s, *([N, len(hats)] if len(dims) == 1 else []), file=w)
        print(*a, file=w)
        if j < 4:
            print(*controls(Y, 50)[0], file=w)
        for h in hats:
            print(*h, file=w)
    print(filename, j, len(a) * (1 + (j < 4)), len(hats), "entries")


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]), sys.argv[3])
