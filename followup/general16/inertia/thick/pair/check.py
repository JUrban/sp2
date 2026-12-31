"""Interval and integer verification of the signed density corrections.

Needs python-flint. All data for the proof are in atoms.txt.
"""

from fractions import Fraction as Q
from math import factorial
from pathlib import Path

from flint import arb, arb_mat, ctx, fmpz_poly

RHO = Q("0.09484")
N = 100
P = 190
Z = Q("6.76")


def ball(x):
    return arb(x.numerator) / int(x.denominator)


def read():
    it = iter(Path(__file__).with_name("atoms.txt").read_text().split())

    def group():
        return [
            (Q(int(next(it)), 760000000), Q(int(next(it)), 10**50)) for _ in range(int(next(it)))
        ]

    A, B = group(), group()
    assert list(it) == []
    for h in A, B:
        assert all(w > 0 and 0 < x <= Z for x, w in h)
    assert min(x for x, w in A) == 1
    assert sum(w for x, w in A) < 10**10
    assert sum(w for x, w in B) < 4 * 10**12
    s = sorted((x * Q(19, 2), w / RHO) for x, w in B if x <= 1)
    assert len(s) == 12
    assert Q("2.22410") <= s[0][0] < s[1][0] <= Q("2.22494")
    assert 7380 <= s[0][1] + s[1][1] <= 7388
    for (x, w), k, m in zip(
        s[2:],
        [
            35180129,
            35228196,
            43786697,
            43898027,
            55101994,
            55206786,
            69037683,
            69174469,
            83191619,
            83499318,
        ],
        [118086, 28625, 456293, 59144, 653014, 3523794, 12553746, 8433270, 38679385, 41748009],
    ):
        assert x == Q(k, 10**7) and abs(w - m) <= Q(m, 100)
    print("positive shells", len(A), len(B), "first mass", float(s[0][1] + s[1][1]))
    return A, B


def jacobi_row(i, r):
    a = arb(8) / (8 + i)
    for j in range(min(i + 1, len(r))):
        yield a * r[j]
        a = a * (i - j) / (i + j + 9)


def roots(n):
    return [(arb(j + 4) / 4).sqrt() for j in range(n)]


def volumes():
    v = (arb.pi() ** 8 / factorial(8)).sqrt()
    return 256 * v, (arb(19) / 2) ** 4 * v


def factors(n, z=1):
    a = arb(1)
    c = -38 * arb.pi() ** 2 * z
    for i in range(n):
        yield a
        a = a * c / ((i + 1) * (i + 8))


def powers(A, n):
    out = [arb(0)] * n
    for x, w in A:
        r = ball(w)
        b = ball(x)
        for i in range(n):
            out[i] = out[i] + r
            r *= b
    return out


def col(v):
    return arb_mat([[x] for x in v])


def tail(n, z):
    a = 38 * arb.pi() ** 2 * z
    ratio = a / ((n + 1) * (n + 8))
    assert ratio < 1
    return a**n * factorial(7) / factorial(n) / factorial(n + 7) / (1 - ratio)


def norm(v):
    return sum(t * t for t in v).sqrt()


def finite(A, B, *, rho=RHO, max_norm=63000000, mass=4 * 10**12):
    # Radial L^2 norms are in the two original physical units.
    ctx.prec = 512
    a, b = volumes()
    r = roots(P)
    D = arb_mat([list(jacobi_row(i, r)) + [0] * (P - 1 - i) for i in range(P)])
    T = list(factors(P))
    H = arb_mat([[D[i, j] for j in range(N)] for i in range(N)])
    K = H.transpose() * arb_mat([[H[i, j] * T[i] for j in range(N)] for i in range(N)]) * (a * b)
    identity = arb_mat([[int(i == j) for j in range(N)] for i in range(N)])
    Jp = (identity + K).inv()
    Jm = (identity - K).inv()
    for J in Jp, Jm:
        assert all(abs(t) < 10**20 for t in J.entries())
        print("max inverse entry, rounded %.6g" % float(max(t.abs_upper() for t in J.entries())))

    def rhs(A, f):
        g = powers(A, P)
        g[0] += f
        return [-x for x in (D.transpose() * col([v * t for v, t in zip(T, g)])).entries()]

    U = [a * t for t in rhs(B, ball(rho))]
    V = [b * t for t in rhs(A, 1)]
    S = col(U[:N])
    R = col(V[:N])
    X = Jp * (S + R)
    Y = Jm * (S - R)
    U[:N] = ((X + Y) / 2).entries()
    V[:N] = ((X - Y) / 2).entries()
    for L in U, V:
        assert norm(L) < max_norm
        assert all(t.rad() < arb("1e-50") for t in L)
    # Off subspace the inverse is the identity.
    matrix_error = a * b * tail(N, 1)
    source_error = (a * mass + b * 10**10) * tail(P, ball(Z))
    assert matrix_error < arb("1e-60")
    assert source_error < arb("1e-40")
    assert 2 * 10**22 * (source_error + 2 * max_norm * matrix_error) < arb("1e-15")
    print("operator error", float(matrix_error), "source error", float(source_error))
    print("finite norms", float(norm(U)), float(norm(V)))
    # Midpoints are dyadic and can be reused at increased precision.
    return [t.mid() for t in U], [t.mid() for t in V]


UNIT = 1 << 90


def verify(p, r2, k=0, depth=0, denominator=1000):
    # x=r2*(k+y)/2^depth, 0<=y<=1. Rounding is downwards.
    if r2 * (k + 1) <= 1 << depth:
        return 0
    if sum(t for t in p[1:] if t < 0) + p[0] >= UNIT // denominator:
        return 1
    assert depth < 24, (r2, k, depth, p[0])
    d = len(p) - 1
    left = [t >> j for j, t in enumerate(p)]
    while len(left) > 1 and not left[-1]:
        left.pop()
    val = fmpz_poly([t << (d - j) for j, t in enumerate(p)])(fmpz_poly([1, 1]))
    right = [int(t) >> d for t in val.coeffs()]
    while len(right) > 1 and not right[-1]:
        right.pop()
    return verify(left, r2, 2 * k, depth + 1, denominator) + verify(
        right, r2, 2 * k + 1, depth + 1, denominator
    )


def exterior(
    A, U, physical, *, rho=RHO, max_norm=63000000, mass=4 * 10**12, denominator=1000, upper=None
):
    R, n, ctx.prec = (13, 1800, 2320) if physical else (6, 850, 1320)
    a, b = volumes()
    v = b if physical else a
    base = ball(rho) if physical else arb(1)
    # Absolute bound by |J_7|<=1, Cauchy and integral of x^-7.
    far = sum(ball(w) / ball(x).sqrt() ** 7 for x, w in A) + v * arb(8).sqrt() * (max_norm + 1)
    limit = far * 645120 / (2 * arb.pi() * arb(38).sqrt() * R) ** 7
    print(R, "tail from this radius", float(limit), "<", float(base))
    assert limit < base
    if upper is not None:
        assert base + limit < upper
    rem = tail(n, ball(Z) * R * R) * (mass + v * max_norm)
    assert rem < arb("1e-18")
    t = powers(A, n)
    # Continuous moments for our midpoint Jacobi polynomials.
    c = [u * s for u, s in zip(U, roots(P))]
    out = []
    for i, f in enumerate(factors(n, R * R)):
        h = arb(8) / (8 + i)
        g = h * c[0]
        for j in range(1, min(P, i + 1)):
            h = h * (i + 1 - j) / (i + j + 8)
            g += h * c[j]
        coeff = (t[i] + v * g) * f
        if not i:
            coeff += base
        z = coeff * UNIT
        assert z.rad() < 1
        # The integer is below every point in the interval.
        j = int(z.mid().floor().unique_fmpz()) - 2
        assert z >= j and z <= j + 5
        out.append(j)
    if upper is not None:
        p = [-j - 5 for j in out]
        p[0] += upper * UNIT
        leaves = verify(p, R * R, denominator=denominator)
        print("checked below", upper, "on", leaves, "intervals", flush=True)
    while len(out) > 1 and not out[-1]:
        out.pop()
    print(
        "integer polynomial",
        n,
        "terms, largest",
        max(abs(j).bit_length() for j in out),
        "bits",
        flush=True,
    )
    leaves = verify(out, R * R, denominator=denominator)
    print("checked", leaves, "intervals", flush=True)


if __name__ == "__main__":
    assert __debug__
    A, B = read()
    U, V = finite(A, B)
    exterior(A, U, False)
    exterior(B, V, True)
