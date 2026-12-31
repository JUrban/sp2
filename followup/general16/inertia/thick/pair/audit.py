"""Independent check in the unscaled monomial basis on continuous functions.

Reads only the shell data. Uses Arb for the integral equations, a direct
Taylor polynomial and symmetric, integer interval subdivision for signs.
"""

from fractions import Fraction
from pathlib import Path

from flint import arb as R
from flint import arb_mat as Mat
from flint import ctx
from flint import fmpz_poly as Poly


def read():
    raw = Path(__file__).with_name("atoms.txt").read_text().splitlines()

    def parse(i):
        j = i + 1 + int(raw[i])
        values = []
        for row in raw[i + 1 : j]:
            z, w = map(int, row.split())
            assert w > 0 and 0 < z <= 5137600000
            values.append((z, w))
        assert values == sorted(values)
        return values, j

    A, i = parse(0)
    B, j = parse(i)
    assert len(raw) == j
    assert A[0] == (760000000, 6800 * 10**50) and A[1][0] > 760000000
    assert B[12][0] > 760000000
    for (z, w), m, f in zip(
        B,
        [
            22241172,
            22249155,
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
        [
            4415,
            2968,
            118086,
            28625,
            456293,
            59144,
            653014,
            3523794,
            12553746,
            8433270,
            38679385,
            41748009,
        ],
    ):
        assert z == 8 * m
        assert abs(Fraction(w, 9484 * 10**45) - f) <= Fraction(f, 100)
    assert 7380 < Fraction(B[0][1] + B[1][1], 9484 * 10**45) < 7388
    for L in A, B:
        assert sum(w for z, w in L) < 10**63
    return A, B


def vals(L):
    return [(R(z) / 760000000, R(w) / 10**50) for z, w in L]


def coeff(i, X=1):
    return (-38 * R.pi() ** 2 * X) ** i * 5040 / (R.fac_ui(i) * R.fac_ui(i + 7))


def error(i, X=1):
    assert 76 * R.pi() ** 2 * X < (i + 1) * (i + 8)
    return 2 * abs(coeff(i, X))


def volume(spectral):
    return R.pi() ** 8 * (R(19) / 2 if spectral else R(4)) ** 8 / 40320


def solve(A, B, *, rho=Fraction("0.09484")):
    ctx.prec = 1050
    n = 256
    r = R(rho.numerator) / rho.denominator
    a, b = volume(False), volume(True)
    c = (a * b).sqrt()
    lam = (b / a).sqrt()
    phi = [coeff(i) for i in range(n)]

    def rhs(L, base):
        atoms = vals(L)
        return [
            -(sum(w * x**i for x, w in atoms) + (base if i == 0 else 0)) * phi[i] for i in range(n)
        ]

    f = rhs(B, r)
    g = rhs(A, 1)

    def equation(sign):
        mat = Mat(
            [
                [int(i == j) + sign * c * phi[i] * 8 / (i + j + 8) for j in range(n)]
                for i in range(n)
            ]
        )
        rev = mat.inv()
        # Sup-norm inverse on C[0,1] via finite-rank factorization
        bound = 1 + c * sum(sum(abs(rev[i, j]) for i in range(n)) * abs(phi[j]) for j in range(n))
        print("sign", sign, "uniform inverse estimate", float(bound))
        assert bound < R("1e65")
        assert bound * c * error(n) < R("1e-200")
        u = (rev * Mat([[x + sign * lam * y] for x, y in zip(f, g)])).entries()
        m = sum(abs(x) for x in u)
        assert m < R("1e65")
        residual = error(n, R(676) / 100) * (1 + lam) * 10**13 + c * error(n) * m
        assert residual * 2 * bound < R("1e-35")
        assert all(t.rad() < R("1e-45") for t in u)
        return [t.mid() for t in u]

    x, y = equation(1), equation(-1)
    H = [(u + v) / 2 for u, v in zip(x, y)]
    K = [(u - v) / (2 * lam) for u, v in zip(x, y)]

    def mid(x):
        assert sum(t.rad() for t in x) < R("1e-40")
        return [t.mid() for t in x]

    return mid(H), mid(K)


scale = 10**24


def recenter(poly, d, a, b):
    # Return a lower polynomial for z=(a+b*t)/d on -1 <= t <= 1.
    degree = len(poly) - 1
    den = d**degree
    numer = Poly([v * d ** (degree - j) for j, v in enumerate(poly)])(Poly([a, b]))
    out = [int(v) // den for v in numer.coeffs()]
    assert out
    out[0] -= len(out)
    while len(out) > 1 and abs(out[-1]) <= 16:
        loss = abs(out.pop())
        out[0] -= loss
    return out


def certify(p, depth=0):
    if p[0] > scale // 400 + sum(abs(x) for x in p[1:]):
        return 1, depth
    assert depth < 22
    a, b = certify(recenter(p, 2, 1, 1), depth + 1)
    c, d = certify(recenter(p, 2, -1, 1), depth + 1)
    return a + c, max(b, d)


def check(L, p, spectral):
    X, n, ctx.prec = (40, 925, 1600) if spectral else (170, 1880, 2780)
    vol = volume(not spectral)
    src = vals(L)
    base = R(1) if spectral else R(9484) / 100000

    def moment(i):
        return vol * sum(8 * t / (i + j + 8) for j, t in enumerate(p))

    norm = sum(moment(i) * t for i, t in enumerate(p)).sqrt()
    assert norm < 62000000
    print("norm", float(norm))
    upper = sum(w / (z**3 * z.sqrt()) for z, w in src) + (vol * 8).sqrt() * (norm + 1)
    far = upper * 5040 / (R.pi() * R(38 * X).sqrt()) ** 7
    print("exterior cutoff", X, "tail", float(far))
    assert far < base
    assert vol * R("1e-32") + error(n, R(676) * X / 100) * (10**13 + vol.sqrt() * norm) < R("1e-20")
    ints = []
    for i in range(n):
        S = moment(i) + sum(w * z**i for z, w in src)
        val = coeff(i, X) * S
        if not i:
            val += base
        v = val * scale
        q = int(v.lower().floor().unique_fmpz())
        assert v.abs_upper() < R("1e700") and v.rad() < 1 and v.lower() >= q
        ints.append(q)
    print("minimum > 0.002", certify(recenter(ints, 2 * X, X + 1, X - 1)))


if __name__ == "__main__":
    assert __debug__
    A, B = read()
    H, K = solve(A, B)
    check(A, H, True)
    check(B, K, False)
