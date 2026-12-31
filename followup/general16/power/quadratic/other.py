"""Second check. Recover the polynomials from integer arguments, then use Bernstein subdivision.
Pure Python with integer and rational arithmetic.
"""

from fractions import Fraction as R
from math import comb, lcm, factorial
from pathlib import Path
from hashlib import sha256
import json, lzma

home = Path(__file__).resolve().parent


def strict(a, depth=0):
    # Bernstein coefficients with the binomial factors divided out
    if min(a) > 0:
        return 1
    assert a[0] > 0 and a[-1] > 0 and depth < 24
    left = []
    right = []
    for j in reversed(range(len(a))):
        left.append(a[0] << j)
        right.append(a[-1] << j)
        a = [x + y for x, y in zip(a, a[1:])]
    return strict(left, depth + 1) + strict(right[::-1], depth + 1)


def integer(a, d):
    assert d % a.denominator == 0
    return (d // a.denominator) * a.numerator


def interpolate(values):
    # Ordinary coefficients at t = 0,...,77 via Newton differences.
    n = len(values) - 1
    d = lcm(*(x.denominator for x in values))
    f = [integer(x, d) for x in values]
    coeff = []
    for k in range(n + 1):
        coeff.append(f[0] * (factorial(n) // factorial(k)))
        f = [j - i for i, j in zip(f, f[1:])]
    g = [coeff.pop()]
    while coeff:
        k = len(coeff) - 1
        g = [x - k * y for x, y in zip([0] + g, g + [0])]
        g[0] += coeff.pop()
    return [R(v, d * factorial(n)) for v in g]


def certify(poly, l, h):
    n = len(poly) - 1
    a = lcm(l.denominator, h.denominator)
    u = integer(l, a)
    v = integer(h - l, a)
    c = lcm(*(i.denominator for i in poly))
    y = [integer(p, c) * a ** (n - i) for i, p in enumerate(poly)]
    # substitute (u+v t)/a
    t = [
        v**k * sum(comb(i, k) * y[i] * u ** (i - k) for i in range(k, n + 1)) for k in range(n + 1)
    ]
    f = factorial(n)
    b = [t[k] * (f // comb(n, k)) for k in range(n + 1)]
    z = [sum(comb(j, k) * b[k] for k in range(j + 1)) for j in range(n + 1)]
    return strict(z)


def add(a, b):
    return [x + y for x, y in zip(a, b)] + a[len(b) :]


def inspect(folder, S):
    old = home.parent.parent / "mean280" / "taper" / "total" / folder
    raw = lzma.open(old / "certificate.json.xz").read()
    assert sha256(raw).hexdigest() == (old / "audit.log").read_text().splitlines()[0].split()[-1]
    d = json.loads(raw)
    N = d["N"]
    h = R(*d["h"])
    print(folder, N, h)
    assert (folder, N, h) in [
        ("eighth", 7040, R(1, 8)),
        ("twentieths", 7045, R(3, 20)),
        ("fifth", 7070, R(1, 5)),
    ]
    b = R(sum(d["b"]), 2 ** (d["bits"] + 10))
    c = R(S["c"], 100000)
    C = R(S["upper"], 100000)
    assert min(b, c, C) > 0 and min(S["p"]) >= 0
    assert len(S["v"]) == len(S["z"]) == 39 and len(S["p"]) == 12
    V, W = S["v"], S["z"]
    unit = 2 ** (10 + d["bits"])
    H = [
        [[block[min(i, j)][abs(i - j)] for j in range(len(block))] for i in range(len(block))]
        for block in d["Y"]
    ]
    assert len(H) == 37

    def prod(x, y):
        return sum(a * b for a, b in zip(x, y))

    def form(M, x, y):
        assert len(M) == len(x) == len(y)
        return prod(x, [prod(row, y) for row in M])

    # Full K price at an angle
    def K(t):
        result = R(0)
        for mesh, idx, x, y, amt in d["tilt"]:
            assert mesh > 0
            amp = 1 - abs(t * mesh - idx)
            if amp > 0:
                result += amp * amt * (x * x + y * y + 2 * x * y * t)
        return 3 * result / 2 ** (d["price_bits"] + 10 + 13)

    # P uses the generating polynomial (1-2tu+u²)^(-7).
    def P(t):
        total = 0
        for j, q in enumerate(S["p"], 1):
            v = sum(
                (-1) ** k * comb(j - k + 6, 6) * comb(j - k, k) * (2 * t) ** (j - 2 * k)
                for k in range(j // 2 + 1)
            )
            total += R(q * v, comb(j + 13, 13))
        return total / 2**40

    assert P(1) == R(sum(S["p"]), 2**40)

    def single(t, right):
        # 6 accounts for 1/2 and the numerator of h.
        a = 3 if right else 6 * t
        z = int(48 * (R(t) - R(1, 2)) / h) if right else 0
        if right:
            assert R(z, 6) == 8 * (R(t) - R(1, 2)) / h

        def row(n):
            return [a**i * 6 ** (n - i) for i in range(n - 1)] + [
                z * 6 ** (n - 1),
                z * z * 6 ** (n - 2),
            ]

        diagonal = 0
        for k in range(36, -1, -1):
            x = row(38 - k)
            diagonal = 36 * (1 - t * t) * diagonal + form(H[k], x, x)
        D = R(diagonal, 6**76 * unit)
        v = R(form(H[0], x, V), 6**38 * unit * 2**150)
        w = R(form(H[0], x, W), 6**38 * unit * 2**150)
        return [(0 if right else D) - c - v, C - P(t) + w - (1 - R(z, 6)) * D]

    cap = (h + 2) / (h + 4)
    breaks = {R(-1), R(1, 2), cap}
    for l, j, *_ in d["tilt"]:
        breaks.update(R(j + k, l) for k in [-1, 0, 1] if -1 < R(j + k, l) < cap)
    # A missing knot changes the piecewise quadratic K. Construct
    # every piece from its endpoints and midpoint.
    for left, right in [(R(-1), R(1, 2)), (R(1, 2), cap)]:
        A, B = map(interpolate, zip(*(single(t, left > 0) for t in range(78))))
        xs = sorted(i for i in breaks if left <= i <= right)
        count = 0
        for l, h0 in zip(xs, xs[1:]):
            w = (h0 - l) / 2
            y0, y1, y2 = [K(l + j * w) for j in range(3)]
            k2 = (y0 - 2 * y1 + y2) / (2 * w * w)
            k1 = (y2 - y0) / (2 * w) - (l + h0) * k2
            k0 = y0 - l * k1 - l * l * k2
            count += certify(add(B, [(1 - N) * i for i in [k0, k1, k2]]), l, h0)
        print("Bernstein", left, right, certify(A, left, right), count)

    def budget(M, t):
        a = R(4, 9) - R(t, 63)
        y = [x - R(N - M, N - 2) * z for x, z in zip(V, W)]
        # t is the coefficient of |v|^2 after dividing the square by A.
        norm = (
            form(H[0], y, y)
            - (1 - t) * form(H[0], V, V)
            + (R(a * (N - M) * M, (N - 2) ** 2) - R((N - M) ** 2, (N - 2) ** 2)) * form(H[0], W, W)
        )
        return (N - 2) * (c * (M - 1) - norm / (unit * 2**302)) - a * M * ((C + b) * M + P(1))

    u, v = R(N * 9, 13), R(N)
    for t in (1, 0):
        q, r, s = (budget(k, t) for k in [u, (u + v) / 2, v])
        assert min(q, s) > 0 and 2 * r > q + s
        print("minimum endpoint floor", t, min(q, s) // 1)


if __name__ == "__main__":
    data = json.loads((home / "correction.json").read_text())
    for name in ["eighth", "twentieths", "fifth"]:
        inspect(name, data[name])
    print("all checks passed")
