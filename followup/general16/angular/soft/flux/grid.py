"""Second check without FLINT or NumPy. Exact tensor interpolation from integer samples."""

from fractions import Fraction as F
from pathlib import Path
from math import comb, lcm, prod
from itertools import product, permutations
import sys

second = "second" in sys.argv
g = F(16, 3) if second else F(21, 4)


def coefficients():
    with open(Path(__file__).with_name("second.txt" if second else "matrix.txt")) as f:
        base = int(next(f))
        c = [list(map(int, next(f).split())) for _ in range(8)]
        d = []
        for _ in range(15):
            a, b, h, p, q, r = map(int, next(f).split())
            d.append([[a, b, h], [b, p, q], [h, q, r]])
    return base, c, d


B = [
    F(1, 4320),
    F(17, 5940),
    F(17, 1056),
    F(151, 2376),
    F(17, 108),
    F(5287, 17160),
    F(323, 990),
    F(323, 2574),
]
if second:
    B[1::2] = [F(19, 12870), F(14, 429), F(4403, 27885), F(1292, 16731)]
base, C, D = coefficients()


def matrix_test():
    for i in range(15):
        A = D[i]
        if i <= 7:
            A = [[B[i] * base * 2] + C[i]] + [[h] + [2 * z for z in row] for h, row in zip(C[i], A)]
        for k in range(1, len(A) + 1):
            det = 0
            for p in permutations(range(k)):
                n = sum(p[j] > p[l] for j in range(k) for l in range(j + 1, k))
                det += (-1) ** n * prod(A[i][q] for i, q in enumerate(p))
            assert det > 0
    for i in range(8):
        x = F(i, 3)
        f = x * (x + 4) ** 2 * (x * x - 1) * (x * x - 4) / 46080
        if second:
            f = x * (x + 1) * (x + 12) * (x * x - 1) * (x * x - 4) / 74880
        assert angular(B, x / 4, 1) == f * rise[7]
    print("All leading determinants positive, angular identity verified")


rise = [prod(range(14, 14 + i)) for i in range(15)]


def angular(b, h, n):
    # Return n^m (14)_m times the zonal series at h/n, m=len(b)-1.
    v, w = 1, 14 * h
    s = b[0]
    k = n * n
    for j in range(1, len(b)):
        s = (j + 13) * s * n + b[j] * w
        if j + 1 < len(b):
            v, w = w, (2 * j + 14) * h * w - j * (j + 13) * k * v
    return s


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
    if min(X) > 0:
        return 1
    assert depth < 55
    # Bisect along the coordinate with the largest edge through the worst control.
    k = X.index(min(X))
    errors = []
    for i, n in enumerate(dims):
        stride = prod(dims[i + 1 :])
        t = (k // stride) % n
        err = max(X[q] for q in range(k - t * stride, k + (n - t) * stride, stride))
        errors.append(err - X[k])
    i = max(range(len(errors)), key=errors.__getitem__)
    n = dims[i]
    left = [[comb(j, k) << (n - 1 - j) for k in range(n)] for j in range(n)]
    right = [v[::-1] for v in left[::-1]]
    return interval(transform(A, i, left), depth + 1) + interval(transform(A, i, right), depth + 1)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def radial(a, n):
    # a/n is the length, v gives coordinates times 9*n^4
    x = 9 * (a * a) - 51 * (n * n) if second else 8 * a * a - 45 * n * n
    return [9 * n**4, 3 * x * n * n, x * x]


def lengths(k):
    lo, hi, d = 229128, 244950, 100000
    if second:
        lo = 230940
    assert lo**2 < g * d * d and hi**2 > 6 * d * d
    return [lo * (k - i) + hi * i for i in range(k + 1)], d * k


def cost(A, a, b):
    return [dot(a, [dot(v, b) for v in M]) for M in A]


def outer():
    radii, H = lengths(32)
    rows = [radial(x, H) for x in radii]
    T = [[cost(D, a, b) for b in rows] for a in rows]

    def at(i, j, k):
        r, t = radii[i], radii[j]
        dn = 28 * r * t
        z = k * ((r + t) ** 2 - 4 * H * H) - dn
        return -angular(T[i][j], z, dn)

    print("Outer", interval(control(make((32, 32, 14), at))), flush=True)


def contact():
    # Use degree 20 in length instead of the minimal degree 18.
    R, H = lengths(20)
    for right in [False, True]:

        def at(i, j):
            r = R[i]
            l, a0 = (3, 4) if second else (4, 5)
            n = 4 * l * H * r * 7
            cut = l * r * r - a0 * H * H
            z = 7 * cut + a0 * j * H * H if right else -n + j * (cut + 4 * l * H * r)
            a = radial(r, H)
            b = [dot(q, a) for q in C]
            v = -angular(b, z, n)
            if not right:
                return v
            # 3/4 * X*(X+4)^2*(X+1)*(4-X^2)/92160
            L = 2 * H * H
            x = 8 * H * H - r * r
            p = 3 * x * (x + 4 * L) ** 2 * (x + L) * (4 * L * L - x * x)
            div = 4 * 92160 * L**6
            if second:
                p = 2 * x * (x + L) ** 2 * (x + 12 * L) * (4 * L * L - x * x)
                div = 3 * 149760 * L**6
            return v * div + base * 9 * H**4 * rise[7] * n**7 * p

        print("Mixed", right, interval(control(make((20, 7), at))))


def diagonal():
    J = [514, 441, 380, 328, 284, 247, 215, 187, 164, 143, 126, 110, 97]
    for i in range(int(second), 12):

        def at(k):
            start = F(84 + i, 16)
            a, b = max(start, g), start + F(1, 16)
            s = a + (b - a) * k / 9
            e = (6 - s) / (6 - g)
            v = [1, 1 - 2 * e, (1 - 2 * e) ** 2]
            j = (J[i] + 16 * (s - start) * (J[i + 1] - J[i])) / 10000
            z = F(3927, 2500) * (6 - s)
            return (
                F(4320 * dot(v, C[0]) - e * sum(cost(D, v, v)), base)
                - (F(201, 200) if second else F(27, 25))
                * (6 - g)
                * F(3927, 2500)
                * (1 - z * z / 6 + z**4 / 120)
                * j
            )

        dim, X = make((9,), at)
        n = lcm(*(x.denominator for x in X))
        assert min(control((dim, [int(x * n) for x in X]))[1]) > 0
    print("Diagonal verified")


if __name__ == "__main__":
    assert __debug__
    matrix_test()
    contact()
    diagonal()
    outer()
