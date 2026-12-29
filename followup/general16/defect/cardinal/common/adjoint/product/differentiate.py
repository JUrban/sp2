"""Independent coefficient verification for the E8 factor.

Linux, Python 3.10+ and python-flint. Run without -O.
"""

import argparse
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import comb, factorial, prod
import multiprocessing as mp

from flint import fmpz_poly, fmpz_mat


x = fmpz_poly([0, 1])
# left and right endpoints for tan(theta/4)
intervals = [
    (0, Fraction(1, 3)),
    (Fraction(1, 3), 1),
    (Fraction(1, 3), Fraction(1, 2)),
    (Fraction(1, 2), 1),
]
shapes = [(0,) * (8 - j) + (1,) * j for j in range(4)] + [
    (0,) * 4 + (2,) * 4,
    (0,) * 4 + (2,) * 3 + (3,),
]
# The base-nine digits encode counts of exponents for each interval.
unit = [[9 ** (9 * j + i) for i in range(9)] for j in range(4)]


def row(f):
    assert f.degree() <= 8
    return [int(f[i]) for i in range(9)]


def prepare(interval):
    r, s = intervals[interval]
    f = r.numerator + s.numerator * x
    g = r.denominator + s.denominator * x
    scale = 4 * (s.numerator * r.denominator - s.denominator * r.numerator)
    assert 8 % scale == 0
    d = f**2 + g**2
    c, h = g**2 - f**2, 2 * f * g
    u = c**2 - h**2
    w = 2 * c * h
    d4 = d**4
    a = list(
        zip(
            *map(
                row,
                (
                    d4,
                    u * d**2,
                    u**2,
                    c * d**3,
                    h * d**3,
                    c * u * d,
                    h * u * d,
                    c**4,
                    w * c**2,
                    w**2,
                ),
            )
        )
    )

    # Return stencils for 8*d/dtheta and 64*d^2/dtheta^2.
    def delta(p):
        return (8 // scale) * (d * p.derivative() - 4 * d.derivative() * p)

    def stencil(order):
        columns = []
        for i in range(9):
            b = x**i
            for _ in range(order):
                b = delta(b)
            columns.append(row(b))
        return [
            [
                (unit[interval][j] - unit[interval][i], columns[j][i])
                for j in range(9)
                if columns[j][i]
            ]
            for i in range(9)
        ]

    return list(zip(a, stencil(1), stencil(2)))


data = [prepare(i) for i in range(4)]


def key(t):
    return sum(unit[i][u] for i, u in zip(shape, t))


def slots(t):
    return [data[i][u] for i, u in zip(shape, t)]


def scalar(t):
    # Numerators of k=k0 + eta*k1 + tau*k2 and h similarly.
    b, e, f, q, y = 1, 0, 0, 0, 0
    m = 0
    C, S, R, T = 1, 1, 0, 0
    for (D, U, V, c, s, cu, su, *_), _, _ in slots(t):
        m = m * D + b * V
        b, e, f, q, y = b * D, e * D + b * U, f * D + e * U, q * D + f * U, y * D + q * U
        C, S, R, T = C * c, S * s, R * c + C * cu, T * s + S * su
    root = 4 * f
    # psi integral part is 16 e4 + 4 sum u_i^2 - 16.
    return (
        16 * b + root,
        96 * b + 14 * root + 16 * y + 4 * m,
        128 * C,
        128 * (6 * C + 2 * R),
        128 * S,
        128 * (6 * S - 2 * T),
    )


def shifts():
    # A shift specified on entire monomial orbits.
    def size(t):
        a = 1
        for interval in set(shape):
            values = [u for j, u in zip(shape, t) if j == interval]
            a *= factorial(len(values)) // prod(factorial(values.count(j)) for j in set(values))
        return a

    moves = {}

    def add(t, i, z):
        assert t[i] == t[i + 1] and shape[i] == shape[i + 1] and 0 < t[i] < 8
        w = list(t)
        w[i] -= 1
        w[i + 1] += 1
        value = z * prod(s[0][0] for s in slots(t))
        moves[key(t)] = moves.get(key(t), 0) + value
        moves[key(w)] = moves.get(key(w), 0) - value * Fraction(size(t), size(w))

    if shape == shapes[0]:
        for n in (6, 7, 8):
            add([0] * (8 - n) + [1] * n, 6, Fraction(1, 32))
    if shape == shapes[3]:
        add([8] * 5 + [2] * 3, 5, Fraction(1))
    return moves


def partial(m, terms):
    a = b = c = d = e = f = 0
    for step, z in terms:
        A, B, C, D, E, F = table[m + step]
        a += z * A
        b += z * B
        c += z * C
        d += z * D
        e += z * E
        f += z * F
    return (a, b, c, d, e, f)


def coeffs(s, eta, tau):
    a, b, c, d, e, f = s
    return a + eta * c + tau * e, b + eta * d + tau * f


def gram(v):
    def entry(i=-1, j=-1):
        return prod(s[0][7 + (w == i) + (w == j)] for w, s in enumerate(v))

    return (
        entry(),
        [entry(i) for i in range(8)],
        [[entry(i, j) for j in range(8)] for i in range(8)],
    )


def check(t):
    m = key(t)
    v = slots(t)
    d = prod(s[0][0] for s in v)
    small = shape == shapes[0]
    if small:
        aa, ab, bb = gram(v)
    grad = [partial(m, s[1]) for s in v]
    hess = {}
    for i, (_, a, b) in enumerate(v):
        hess[i, i] = partial(m, b)
        for j in range(i):
            hess[i, j] = partial(m, ((r + s, u * w) for r, u in a for s, w in v[j][1]))
    padding = net.get(m, 0)
    for eta, tau in product((-1, 1), repeat=2):
        k, h = coeffs(table[m], eta, tau)
        assert min(k, h + 8 * k, h - 52 * k + 7680 * d) + padding >= 0, (t, eta, tau)
        g = [coeffs(s, eta, tau) for s in grad]
        H = {ij: coeffs(s, eta, tau) for ij, s in hess.items()}
        for p in (0, 128, 256):
            # Lower triangle of 192 times the coefficient.
            B = [[0] * 10 for i in range(10)]
            B[0][0] = 192 * 768 * k
            B[1][1] = 192 * p * k
            iso = 24 * (116 * (k + p * d) + 128 * d + h + p * k + max(-8 * p, 52 * p - 7680) * d)
            for i, (l, j) in enumerate(g):
                B[i + 2][0] = 24 * j
                B[i + 2][1] = 24 * p * l
                B[i + 2][i + 2] = iso
            for (i, j), (u, r) in H.items():
                B[i + 2][j + 2] += 3 * (r + (p - 4) * u)
            if small and eta == 1 and p == 256:
                B[0][0] -= 192 * 768 * 256 * aa
                B[1][1] -= 192 * 256**2 * aa
                for i in range(8):
                    B[i + 2][0] += 192 * 1920 * ab[i]
                    B[i + 2][1] += 192 * 15360 * ab[i]
                    for j in range(i + 1):
                        B[i + 2][j + 2] -= 192 * 3624 * bb[i][j]
            if small and eta == -1:
                if p:
                    B[1][1] -= 288 * p * sum(bb[i][i] for i in range(8))
                    for i in range(8):
                        B[i + 2][1] -= 768 * p * ab[i]
                        B[i + 2][i + 2] -= 2048 * p * aa
                else:
                    for i in range(8):
                        for j in range(i + 1):
                            B[i + 2][j + 2] -= 192 * 8 * bb[i][j]
            # p=0 gives an identically zero middle row. Drop it.
            idx = range(10) if p else (0, *range(2, 10))
            c = padding.denominator
            z = 192 * padding.numerator
            T = [[-c * B[max(i, j)][min(i, j)] - (z if i == j else 0) for j in idx] for i in idx]
            assert all(y >= 0 for y in fmpz_mat(T).charpoly().coeffs()), (t, eta, tau, p)
    return 1


def trials():
    groups = [combinations_with_replacement(range(9), shape.count(j)) for j in sorted(set(shape))]
    for block in product(*groups):
        yield sum(block, ())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument(
        "--quick", action="store_true", help="check all modified terms and a sample of each box"
    )
    parser.add_argument("--boxes", nargs="+", type=int, choices=range(6), default=list(range(6)))
    args = parser.parse_args()
    global shape, table, net
    total = 0
    for box in args.boxes:
        shape = shapes[box]
        net = shifts()
        table = {key(t): scalar(t) for t in trials()}
        assert len(table) == prod(comb(8 + shape.count(i), 8) for i in set(shape))
        assert set(net) <= set(table)
        ts = (t for j, t in enumerate(trials()) if not args.quick or j % 503 == 0 or key(t) in net)
        with mp.get_context("fork").Pool(args.jobs) as pool:
            n = sum(pool.imap_unordered(check, ts, chunksize=48))
        assert args.quick or n == len(table)
        print("box", box, "exponents", n, "altered", len(net), "matrices", 12 * n, flush=True)
        total += n
        table = {}
    print(
        "PASS",
        12 * total,
        "matrix coefficients",
        "(sample)" if args.quick else "(all requested boxes)",
    )


if __name__ == "__main__":
    main()
