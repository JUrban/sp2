"""Integer proof of the three radial function estimates, with the given normalizations."""

from math import comb, factorial
from pathlib import Path
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Enable assertions")

ROOT = Path(__file__).resolve().parent
P, *DATA = ([int(z) for z in row.split()] for row in (ROOT / "data.txt").read_text().splitlines())
UNIT = 10**10
A, B, C = 302_000, 17_500, 359_000
L = 9_840_000_000
DEG = 112


def at(p, x):
    s = 0
    for v in reversed(p):
        s = s * x + v
    return s


def change(p, a, b):
    """Coefficients of p(a+b*x)."""
    return [
        b**i * sum(comb(j, i) * p[j] * a ** (j - i) for j in range(i, len(p)))
        for i in range(len(p))
    ]


def split(c):
    """Coefficients in the binomial basis after bisection. Common factor 2^degree."""
    l = []
    r = []
    while c:
        l.append(c[0] * 2 ** (len(c) - 1))
        r.append(c[-1] * 2 ** (len(c) - 1))
        c = [x + y for x, y in zip(c, c[1:])]
    return l, r[::-1]


def coeffs(p, a, b):
    """Bernstein coefficients on [a,b] multiplied by degree factorial."""
    n = len(p) - 1
    v = [u * factorial(j) * factorial(n - j) for j, u in enumerate(change(p, a, b - a))]
    return [sum(comb(i, j) * v[j] for j in range(i + 1)) for i in range(n + 1)]


def leaves(c, depth=42):
    if min(c) >= 0:
        return 1
    assert min(c[0], c[-1]) >= 0 and depth > 0
    l, r = split(c)
    return leaves(l, depth - 1) + leaves(r, depth - 1)


def den(j):
    return 6400**j * factorial(j) * (factorial(j + 7) // 5040)


def taylor(i):
    d = den(DEG)
    assert max(k * k * 100 for k, *v in DATA) * den(DEG) < den(DEG + 1)
    # Alternating tails at each frequency on [0,100]. Round the aggregate error upward.
    e = sum(abs(v[i]) * (k * k * 100) ** (DEG + 1) for k, *v in DATA)
    err = (d * e + den(DEG + 1) - 1) // den(DEG + 1)
    assert 10**10 * err < d
    p = [(d // den(j)) * sum(v[i] * (-k * k) ** j for k, *v in DATA) for j in range(DEG + 1)]
    return p, err


def main():
    assert len(P) == 8 and min(P) >= 0
    for k, u, v, w in DATA:
        assert k > 0 and u > 0 and w > 0 and u * w >= v * v
    d = den(DEG)
    (f, r), (g, s), (h, t) = [taylor(i) for i in range(3)]
    p = change(P, 4, -1)
    assert len(p) <= len(g)
    # f, g, h in units of 10^-10, P in units of 10^-9
    checks = [
        (
            "inner",
            [
                x - 10 * d * y - (s if i == 0 else 0)
                for i, (x, y) in enumerate(zip(g, p + [0] * (len(g) - len(p))))
            ],
            0,
            4,
        ),
        ("outer f", [d * A - r - f[0]] + [-x for x in f[1:]], 4, 100),
        ("outer g", [d * B - s + g[0]] + g[1:], 4, 100),
    ]
    for name, row, a, b in checks:
        print(name, "leaves", leaves(coeffs(row, a, b)))
    for x in range(4, 101, 2):
        assert at(h, x) + t <= C * d
    print("outer h at even arguments through 100")
    for j, kmax in enumerate((A, B, C)):
        assert sum(abs(v[j]) * 5040 * Q(8, k) ** 7 for k, *v in DATA) < kmax
    print("all tails beyond 100")
    F = sum(x[1] for x in DATA)
    H = sum(x[3] for x in DATA)
    assert F * d == f[0] and H * d == h[0]
    assert 320 * at(P, 2) >= L
    print("F H A B C L", F, H, A, B, C, L)
    for m in [1, 100, 1000, 2000, 3000, 4000, 4320, 4321, 5000, 5500, 5521]:
        assert L > m * B
        u = (L - m * B) ** 2 - A * m * (H + (m - 1) * C)
        v = (F - A) * (H + (m - 1) * C)
        assert v < u
        print("m", m, "n <=", m * v // u)
    print("verified")


if __name__ == "__main__":
    main()
