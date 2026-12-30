"""Independent exact check using only the Python standard library.

No flint polynomials or matrices. Interpolate all angular inequalities after
direct evaluation. Use the Laguerre series and an alternating Taylor pair.
"""

from functools import lru_cache as memo
from fractions import Fraction as Q
from math import comb, factorial as fac, lcm, prod
from itertools import product
from pathlib import Path
import sys, json


def positive(rows):
    a = [[Q(e) for e in row] for row in rows]
    while a:
        assert a[0][0] > 0
        a = [[t - row[0] * v / a[0][0] for t, v in zip(row[1:], a[0][1:])] for row in a[1:]]


def load(f):
    global A, eta, z, l, h, m, M, N, shift, extra
    doc = json.loads(Path(f).read_text())
    N = doc["scale"]
    assert doc["k"] == 5 and N == 10**14
    z = doc["z"]
    l = doc["l"]
    h = doc["top"]
    eta = doc["eta"]
    M = Q(doc["M"])
    shift = doc.get("shift", 0)
    extra = "shift" in doc
    assert shift in (-1, 0, 1)
    if not extra:
        assert Q(Path(f).stem[1:]) == M
    assert len(z) == 70 and len(l) == 4 and min(eta, h) > 0
    A = []
    for a, b, c, d, e, g, i, j, k, r in doc["G"]:
        mat = [[a, b, c, d], [b, e, g, i], [c, g, j, k], [d, i, k, r]]
        positive(mat if A else [[h] + l] + [[u] + row for u, row in zip(l, mat)])
        A.append(mat)
    m = len(A) - 1
    assert m in (9, 11)
    mixed.cache_clear()


@memo(None)
def basis(x):
    y = 1 - x
    return y**3, 3 * x * y * y, 3 * x * x * y, x**3


@memo(None)
def mixed(x, y):
    V, W = basis(x), basis(y)
    return [sum(a * b * t for a, row in zip(V, R) for b, t in zip(W, row)) for R in A]


@memo(None)
def gegen(j):
    return [
        Q((-1) ** i * fac(6 + j - i), 720 * fac(i) * fac(j - 2 * i) * comb(13 + j, j))
        for i in range(1 + j // 2)
    ]


def kernel(x, y, d):
    # The dot product and two radii are computed on the original length scale.
    a, b = 4 + 2 * x, 4 + 2 * y
    t = (a + b - d) / 4
    s = a * b / 16
    u = [1]
    v = [1]
    for _ in range(m):
        u.append(t * u[-1])
    for _ in range(m // 2):
        v.append(s * v[-1])
    return sum(
        c * sum(w * u[j - 2 * i] * v[i] for i, w in enumerate(gegen(j)))
        for j, c in enumerate(mixed(x, y))
    )


def g(x):
    return (1 + x / 2) ** 5


def weight(x):
    return (1 - x) / g(x)


def q(x):
    return (1 - x) * (1 - x + Q(11, 50) * x * x + Q(3, 50) * x * (1 - x) * (6 * x - 1))


def angular(x, y, z):
    def term(a, b, c):
        return eta * (1 - c) ** 4 * q(a) * q(b) - weight(a) * weight(b) * kernel(a, b, 4 + 2 * c)

    return g(x) * g(y) * g(z) * (term(x, y, z) + term(z, x, y) + term(y, z, x))


def long_edge(x, y, t):
    return -kernel(x, y, 6 * (1 - t) + 2 * (8 + 2 * x + 2 * y) * t)


def laguerre(z):
    return [
        (-1) ** k
        * sum(Q(v * comb(j + 7, j - k), fac(k) * comb(j + 7, j)) for j, v in enumerate(z) if j >= k)
        for k in range(len(z))
    ]


def power(c, x):
    r = 0
    for v in reversed(c):
        r = r * x + v
    return r


def tail(c, b):
    # Homogeneous integer coefficients at t=b+y/(1-y) in Bernstein form.
    n = len(c) - 1
    a = [
        sum(c[j] * comb(j, i) * b ** (j - i) for j in range(i, n + 1)) / comb(n, i)
        for i in range(n + 1)
    ]
    D = lcm(*(x.denominator for x in a))
    Y = [int(x * D) for x in a]
    assert Y[0] > 0 and Y[-1] > 0
    return interval(((n + 1,), Y))


def short(x, poly, n):
    d = 4 + 2 * x
    val = Q(1)
    for k in range(n, 0, -1):
        val = 1 - 2 * d * val / k
    diag = sum(u * v for u, v in zip(l, basis(x)))
    return g(x) ** 2 * (
        2 * weight(x) * diag
        - weight(x) ** 2 * kernel(x, x, 0)
        - (M * eta + N * shift) * (1 - x) ** 4
        - 5000 * val * power(poly, 4 * d)
    )


def interpolation(m):
    # Lagrange polynomials in y=x/(1-x), all multiplied by m!*(1+y)^m.
    columns = []
    for j in range(m + 1):
        p = [(-1) ** (m - j) * comb(m, j)]
        for i in range(m + 1):
            if i == j:
                continue
            p = [(m - i) * a - i * b for a, b in zip([0] + p, p + [0])]
        columns.append(p)
    scale = lcm(*(comb(m, i) for i in range(m + 1)))
    return [[v * (scale // comb(m, i)) for v in z] for i, z in enumerate(zip(*columns))]


def make(dim, func):
    data = [func(*v) for v in product(*(range(d + 1) for d in dim))]
    return tuple(d + 1 for d in dim), data


def transform(A, axis, M):
    dims, X = A
    length = dims[axis]
    stride = prod(dims[axis + 1 :])
    Y = [0] * len(X)
    for i in range(0, len(X), length * stride):
        for j in range(i, i + stride):
            v = X[j : j + length * stride : stride]
            Y[j : j + length * stride : stride] = [sum(map(int.__mul__, row, v)) for row in M]
    return dims, Y


def control(A):
    for i, n in enumerate(A[0]):
        A = transform(A, i, interpolation(n - 1))
    return A


def interval(A, depth=0):
    dims, X = A
    if min(X) >= 0:
        return 1
    assert depth < 110
    # Bisect along the coordinate with the largest edge through the worst control.
    k = X.index(min(X))
    errors = []
    for i, n in enumerate(dims):
        stride = prod(dims[i + 1 :])
        t = (k // stride) % n
        err = max(X[q] for q in range(k - t * stride, k + (n - t) * stride, stride))
        errors.append(err - X[k])
    i = depth % len(dims) if depth > 16 else max(range(len(errors)), key=errors.__getitem__)
    n = dims[i]
    left = [[comb(j, k) << (n - 1 - j) for k in range(n)] for j in range(n)]
    right = [v[::-1] for v in left[::-1]]
    return interval(transform(A, i, left), depth + 1) + interval(transform(A, i, right), depth + 1)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def show(deg, fun, title):
    shape, X = make(deg, lambda *js: fun(*(Q(j, n) for j, n in zip(js, deg))))
    l = lcm(*(x.denominator for x in X))
    Y = [x.numerator * (l // x.denominator) for x in X]
    print(title, "nodes", len(Y), "boxes", interval(control((shape, Y))), flush=True)


def check(file):
    load(file)
    P = laguerre(z)
    J = laguerre([(-1) ** i * v for i, v in enumerate(z)])
    assert (not any(z)) if shift == 1 else J[0] > 0
    print("M", M, "positive matrices", m + 1, flush=True)
    if shift != 1:
        print("rays", tail(J, 0), tail([-v for v in P], 24), flush=True)
    for n in (0,) if shift == 1 else (74, 75):
        show((n + 79,), lambda t: short(t, P, n), f"Taylor {n}")
    show((m + 5,) * 3, angular, "short triangle")
    show((m + 3, m + 3, m), long_edge, "long edge")
    if extra:
        print(
            "extra",
            shift,
            "constant",
            (5000 * P[0] + h) / N,
            "density",
            5000 * J[0] / N,
            "price",
            Q(eta, N),
        )
        return
    unit = Q(256, fac(8) * 5000) / J[0]
    print("affine bound", unit * (5000 * P[0] + h), unit * eta, flush=True)


def pairs(path):
    z = [Q(v, 10**14) for v in json.loads(Path(path).read_text())]
    assert len(z) == 100
    P = laguerre(z)
    J = laguerre([(-1) ** i * v for i, v in enumerate(z)])
    assert J[0] > 0
    print("pairs", tail(J, 0), tail([-v for v in P], 24), 5000 * P[0], 5000 * J[0])

    def test(t, n):
        s = 4 + 2 * t
        v = sum((-2 * s) ** k / fac(k) for k in range(n + 1))
        return (1 - t) ** 4 - 5000 * v * power(P, 4 * s)

    for n in (74, 75):
        show((99 + n,), lambda x: test(x, n), f"pair Taylor {n}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for f in sys.argv[1:] or sorted(Path(__file__).with_name("data").glob("*.json")) + sorted(
        Path(__file__).with_name("extra").glob("*.json")
    ) + [Path(__file__).with_name("pairs.json")]:
        (pairs if Path(f).name == "pairs.json" else check)(f)
