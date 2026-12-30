"""Two exact checks of the radius estimates in the bisecting plane."""

from fractions import Fraction as Q
from math import comb
from itertools import product
from flint import fmpq_mpoly_ctx

assert __debug__
d, x, y = fmpq_mpoly_ctx.get(("d", "x", "y")).gens()


def indices(shape):
    return product(*(range(k + 1) for k in shape))


def bern(f, shape):
    assert all(n <= m for n, m in zip(f.degrees(), shape, strict=True))
    cf = [(tuple(map(int, i)), Q(int(c.p), int(c.q))) for i, c in f.to_dict().items()]
    for node in indices(shape):
        a = Q(0)
        for exp, c in cf:
            v = c
            for n, i, j in zip(shape, node, exp):
                if i < j:
                    v = 0
                    break
                v *= Q(comb(i, j), comb(n, j))
            a += v
        yield a


def sample(shape, fun):
    # Evaluate at the regular grid, then solve three Bernstein interpolation problems.
    coeff = {p: fun(*(Q(i, n or 1) for i, n in zip(p, shape))) for p in indices(shape)}
    for axis, n in enumerate(shape):
        if not n:
            continue

        def step(p, j):
            return (*p[:axis], j, *p[axis + 1 :])

        grid = [Q(i, n) for i in range(n + 1)]
        rows = [[comb(n, j) * v**j * (1 - v) ** (n - j) for j in range(n + 1)] for v in grid]
        for p in indices(shape):
            if p[axis]:
                continue
            A = [row + [coeff[step(p, j)]] for j, row in enumerate(rows)]
            for j in range(n + 1):
                u = A[j][j]
                assert u
                A[j] = [w / u for w in A[j]]
                for i in range(n + 1):
                    if i != j:
                        A[i] = [a - A[i][j] * b for a, b in zip(A[i], A[j])]
            for j, row in enumerate(A):
                coeff[step(p, j)] = row[-1]
    return [coeff[p] for p in indices(shape)]


for bound, rate in [(Q(5), Q(17, 25)), (Q(1, 2), Q(39, 50))]:
    print("D through", bound, "discount", rate)
    for D0 in [0, bound]:
        assert (Q(18, 5) - (1 - rate) * D0) / 4 + 3 * (Q(3, 5) + rate * D0) ** 2 / (
            16 * (1 + D0)
        ) <= 1
    D = d * bound.numerator / bound.denominator
    e = D * rate.numerator / rate.denominator
    X, Y = 3 * x / 5, 3 * y / 5

    def radius(W):
        return (3 + W - D + e) * (1 + D) - (W + e) ** 2 / 4

    m = 1 + (X + Y) / 3 + (X + Y) ** 2 / 12
    A = (2 + X + Y - 2 * (D - e)) * (1 + D) + (X + e) * (Y + e) / 2
    F = 4 * m * m * radius(X) * radius(Y) - 9 * A * A

    def scalars(l, u, v):
        b = 1 + bound * l
        r, s = Q(3, 5) * u + rate * (b - 1), Q(3, 5) * v + rate * (b - 1)
        R, S = (4 + r - b) / 4, (4 + s - b) / 4
        U, V = R - r * r / (16 * b), S - s * s / (16 * b)
        z = Q(3, 5) * (u + v)
        c = (12 + 4 * z + z * z) / 36
        return 4 * b * U, (12 * b) ** 2 * (4 * c * c * U * V - (R + S + r * s / (8 * b) - 1) ** 2)

    for i, (pol, shape) in enumerate([(radius(X), (2, 2, 0)), (F, (4, 6, 6))]):
        a = list(bern(pol, shape))
        b = sample(shape, lambda u, v, w: scalars(u, v, w)[i])
        assert a == b
        assert min(a) >= 0 and (i or min(a) > 0)
        print(shape, len(a), "match, minimum", min(a), "zeros", a.count(0))
