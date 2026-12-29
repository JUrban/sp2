"""Second check of the D16+ matrix certificate.

Differentiates scalar polynomial coefficients. Uses characteristic polynomials
of the full 17 by 17 matrices, without separating contrast spaces. Linux,
Python 3.10+ and python-flint. Run in this directory.
"""

import argparse
from fractions import Fraction
from itertools import combinations_with_replacement
from math import factorial, prod
import multiprocessing as mp
from pathlib import Path
from flint import fmpz_mat, fmpz_poly

x = fmpz_poly([0, 1])
d = 1 + 2 * x + 2 * x**2
c = 1 + 2 * x
h = 2 * x + 2 * x**2
a = c**2 - h**2
w = 2 * c * h
r = 2 * (a - d * (c - h))
den = d**4

# Keys encode the multiplicities of the nine exponents.
unit = [17**j for j in range(9)]


def key(t):
    return sum(unit[i] for i in t)


def scalar(t):
    # Evaluate coefficient multiplication by d^4 + z*a*d^2, degree <= 4 in z.
    b, e, f, u, v = 1, 0, 0, 0, 0
    q, C, H = 0, 1, 1
    for i in t:
        y, z = D[i], A[i]
        q = q * y + b * A2[i]
        C *= CH[0][i]
        H *= CH[1][i]
        b, e, f, u, v = b * y, e * y + b * z, f * y + e * z, u * y + f * z, v * y + u * z
    roots = 4 * f
    F0 = 480 * b + 30 * roots + 4 * q - 32 * b + 16 * v
    return b, roots, F0, 32768 * C, 32768 * H


def row(p):
    assert p.degree() <= 8
    return [int(p[i]) for i in range(9)]


D, A, A2, R = map(row, (den, a * d**2, a**2, r**2))
CH = [row(i * d**3) for i in (c, h)]


# Four times d/dtheta maps numerator P to d P' - 4 d' P.
def derivative(t):
    step = []
    for i in range(9):
        op = d * (x**i).derivative() - 4 * d.derivative() * x**i
        assert op.degree() <= 8
        if op[t]:
            step.append((unit[i] - unit[t], int(op[t])))
    return step


diff = [derivative(t) for t in range(9)]


def second(t):
    step = []
    for i in range(9):
        op = x**i
        for _ in range(2):
            op = d * op.derivative() - 4 * d.derivative() * op
        if op[t]:
            step.append((unit[i] - unit[t], int(op[t])))
    return step


dd = [second(t) for t in range(9)]


def payments():
    # Keep coefficients unnormalized, dividing by the permutation orbit size.
    def orbit(counts):
        return factorial(16) // prod(factorial(k) for k in counts)

    net = {}
    for s in Path("trans.txt").read_text().splitlines():
        *n, k, p = map(int, s.split())
        assert len(n) == 9 and sum(n) == 16 and min(n) >= 0
        assert 0 < k < 8 and n[k] >= 2 and p > 0
        t = tuple(i for i, v in enumerate(n) for _ in range(v))
        source = key(t)
        target = source - 2 * unit[k] + unit[k - 1] + unit[k + 1]
        value = p * prod(D[i] for i in t)
        net[source] = net.get(source, 0) - value
        m = n[:]
        m[k] -= 2
        m[k + 1] += 1
        m[k - 1] += 1
        net[target] = net.get(target, 0) + Fraction(value * orbit(n), orbit(m))
    return net


class Product:
    """A product of one function with at most two positions replaced."""

    def __init__(self, t, P):
        self.v = [int(P[i]) for i in t]
        self.zero = self.v.count(0)
        self.p = prod(v for v in self.v if v)

    def replace(self, *ij):
        v = self.v
        count = self.zero
        m = 1
        for i in ij:
            if v[i]:
                m *= v[i]
            else:
                count -= 1
        return 0 if count else self.p // m


def matrix(t):
    return [[0] * 17 for _ in range(17)]


def dyads(t, cosine):
    f = c if cosine else h
    sign = 1 if cosine else -1
    sq = Product(t, f**2 * d**2)
    cross = [int((w * f * d)[i]) for i in t]
    diag = [int((w**2)[i]) for i in t]
    M = matrix(t)
    M[0][0] = 100000 * sq.replace()
    for i in range(16):
        M[0][i + 1] = sign * 17280 * cross[i] * sq.replace(i)
        M[i + 1][i + 1] = 3584 * diag[i] * sq.replace(i)
        for j in range(i + 1, 16):
            M[i + 1][j + 1] = 3584 * cross[i] * cross[j] * sq.replace(i, j)
    return M


def square(t):
    sq = Product(t, den)
    v = [int((r * d**2)[i]) for i in t]
    M = matrix(t)
    for i in range(16):
        M[i + 1][i + 1] = 16 * R[t[i]] * sq.replace(i)
        for j in range(i + 1, 16):
            M[i + 1][j + 1] = 16 * v[i] * v[j] * sq.replace(i, j)
    return M


def check(t):
    m = key(t)
    b, root, F0, C, H = table[m]
    # Build three upper triangles, all scaled by 16.
    J = matrix(t)
    co = matrix(t)
    si = matrix(t)
    J[0][0] = 16 * 1875 * (16 * b + root // 2)
    s = 16 * 30 * (16 * b + root // 2)
    for i, ti in enumerate(t):
        for step, weight in diff[ti]:
            _, _, x0, xc, xh = table[m + step]
            J[0][i + 1] -= 4 * weight * x0
            co[0][i + 1] -= 4 * weight * xc
            si[0][i + 1] -= 4 * weight * xh
        for j in range(i, 16):
            if i == j:
                stencil = dd[ti]
                f, g, h0 = s + 2 * (F0 - 6 * root), 2 * C, 2 * H
            else:
                stencil = ((a + b0, c * d) for a, c in diff[ti] for b0, d in diff[t[j]])
                f, g, h0 = 0, 0, 0
            for step, weight in stencil:
                _, p, x0, xc, xh = table[m + step]
                f += weight * (x0 - 6 * p)
                g += weight * xc
                h0 += weight * xh
            J[i + 1][j + 1] = f
            co[i + 1][j + 1] = g
            si[i + 1][j + 1] = h0
    Y = dyads(t, True)
    Z = dyads(t, False)
    R0 = square(t)
    credit = 16 * net.get(m, 0)
    p, q = credit.numerator, credit.denominator
    for v in [-1, 1]:
        for w in [-1, 1]:
            B = matrix(t)
            for i in range(17):
                for j in range(i, 17):
                    y = R0[i][j]
                    if v > 0:
                        y += Y[i][j]
                    if w > 0:
                        y += Z[i][j]
                    B[i][j] = B[j][i] = q * (16 * y - J[i][j] - v * co[i][j] - w * si[i][j]) + (
                        p if i == j else 0
                    )
            # det(t I + Q) has no positive real root iff all eigenvalues
            # of real symmetric Q are nonnegative.
            assert all(a >= 0 for a in fmpz_mat(B).charpoly().coeffs()), (t, v, w)
    return 1


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument(
        "--quick", action="store_true", help="only test coefficients at transfer endpoints"
    )
    args = parser.parse_args()
    global table, net
    net = payments()
    table = {key(t): scalar(t) for t in combinations_with_replacement(range(9), 16)}
    assert len(table) == 735471 and all(k in table for k in net)
    print("prepared", len(table), "multisets, payments at", len(net), flush=True)
    total = 0
    trials = (
        t for t in combinations_with_replacement(range(9), 16) if not args.quick or key(t) in net
    )
    with mp.get_context("fork").Pool(args.jobs) as pool:
        for i in pool.imap_unordered(check, trials, chunksize=32):
            total += i
            if total % 100000 == 0:
                print("checked", total, flush=True)
    assert total == (len(net) if args.quick else len(table))
    print(
        "PASS",
        total,
        "exponents up to permutation,",
        4 * total,
        "full characteristic polynomial checks",
    )


if __name__ == "__main__":
    main()
