"""Exact radial and angular tests for the weighted mean transfer."""

import sys, json
from pathlib import Path
from math import comb, factorial
from itertools import combinations_with_replacement
from flint import fmpq as Q, fmpq_poly as P, fmpq_mat, fmpq_mpoly_ctx
from fractions import Fraction

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
from subdivide import show, ray, expand, segment

ctx = fmpq_mpoly_ctx.get(("x", "y", "u"))
x, y, u = ctx.gens()
one = 1 + 0 * x


def v(t):
    return [comb(3, j) * t**j * (1 - t) ** (3 - j) for j in range(4)]


def g(t):
    return (1 + t / 2) ** 5


def q(t):
    return (1 - t) * (1 - Q(53, 50) * t + Q(16, 25) * t**2 - Q(9, 25) * t**3)


def F(A, X, Y, d):
    t = 1 + (X + Y) / 4 - d / 8
    B = (1 + X / 2) * (1 + Y / 2)
    U = [1 + X * 0, t]
    for j in range(1, len(A) - 1):
        U.append(((2 * j + 14) * t * U[-1] - j * B * U[-2]) / (j + 14))
    V, W = v(X), v(Y)
    return sum(
        a * sum(b * c * r for b, row in zip(V, M) for c, r in zip(row, W)) for a, M in zip(U, A)
    )


def coef(doc):
    N = doc["scale"]
    assert doc["k"] == 5 and len(doc["l"]) == 4 and len(doc["G"]) >= 2
    b = [Q(v, N) for v in doc["l"]]
    h = Q(doc["top"], N)
    p = Q(doc["eta"], N)
    assert h > 0 and p > 0
    A = []
    for r in doc["G"]:
        M = [[0] * 4 for _ in range(4)]
        for t, (i, j) in zip(r, combinations_with_replacement(range(4), 2), strict=True):
            M[i][j] = M[j][i] = Q(t, N)
        R = M if A else [[h] + b] + [[a] + row for a, row in zip(b, M)]
        for k in range(1, len(R) + 1):
            assert fmpq_mat([row[:k] for row in R[:k]]).det() > 0
        A.append(M)
    return A, b, h, p


def check(path):
    doc = json.loads(Path(path).read_text())
    N = doc["scale"]
    M = Q(str(Fraction(str(doc["M"]))))
    shift = doc.get("shift", 0)
    assert shift in (-1, 0, 1)
    A, b, h, p = coef(doc)
    print("M", M, "positive matrices", len(A), flush=True)
    z = [Q(t, N) for t in doc["z"]]
    Y = expand(z)
    J = expand(z, True)
    t = P([0, 1])
    if shift == 1:
        assert not any(z)
    else:
        assert J(0) > 0
        print("radial", ray(J), ray(-Y(24 + t)), flush=True)
    D = (
        g(t) ** 2 * (M * p + shift) * (1 - t) ** 4
        - 2 * (1 - t) * g(t) * sum(a * c for a, c in zip(v(t), b))
        + (1 - t) ** 2 * F(A, t, t, 0 * t)
    )

    def series(v):
        return sum(v**k / factorial(k) for k in range(71))

    assert Q(2 * 12**71, factorial(71)) < Q(1, 10**18)
    radial = 5000 * g(t) ** 2 * Y(16 + 8 * t) * series(4 - 4 * t) / series(Q(12))
    if shift == 1:
        D, r = divmod(D, 1 - t)
        assert not r
        print("local", segment(-D, Q(0), Q(1)))
    for sign in [] if shift == 1 else [-1, 1]:
        print(
            "short", sign, segment(-D - radial * (1 + sign * Q(1, 10**17)), Q(0), Q(1)), flush=True
        )

    def cyc(i, j, k):
        return g(k) * (
            (1 - i) * (1 - j) * F(A, i, j, 4 + 2 * k) - p * g(i) * g(j) * q(i) * q(j) * (1 - k) ** 4
        )

    show(-cyc(x, y, u) - cyc(y, u, x) - cyc(u, x, y), "triangle")
    show(-F(A, x, y, 6 + u * (10 + 4 * (x + y))), "long")
    if "shift" in doc:
        print("extra", shift, "constant", 5000 * Y(0) + h, "density", 5000 * J(0), "price", p)
        return
    a = Q(256, factorial(8)) * (Y(0) + h / 5000) / J(0)
    slope = Q(256, factorial(8)) * p / 5000 / J(0)
    R = a * factorial(8) * 16 / Q(3141592653589793, 10**15) ** 8
    print("affine bound", a, slope)
    print("physical density", "%.14f" % float(a), "ratio", "%.12f" % float(R))


def pairs(path):
    z = [Q(t, 10**14) for t in json.loads(Path(path).read_text())]
    Y = expand(z)
    J = expand(z, True)
    t = P([0, 1])
    assert J(0) > 0
    print("pairs", ray(J), ray(-Y(24 + t)), 5000 * Y(0), 5000 * J(0))

    def series(v):
        return sum(v**k / factorial(k) for k in range(71))

    assert Q(2 * 12**71, factorial(71)) < Q(1, 10**18)
    radial = 5000 * Y(16 + 8 * t) * series(4 - 4 * t) / series(Q(12))
    for sign in [-1, 1]:
        print(
            "pair interval",
            sign,
            segment((1 - t) ** 4 - radial * (1 + sign * Q(1, 10**17)), Q(0), Q(1)),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for f in sys.argv[1:] or sorted((here / "data").glob("*.json")) + sorted(
        (here / "extra").glob("*.json")
    ) + [here / "pairs.json"]:
        (pairs if Path(f).name == "pairs.json" else check)(f)
