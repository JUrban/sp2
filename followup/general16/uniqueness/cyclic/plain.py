"""Independent check of the 48 operators. Uses Python 3.10+ standard library.

Uses a second pair of Gauss rules. Enclose nodes by sign changes, evaluate
the angular integral in powers of the cosine, then apply explicit integer
Gegenbauer coefficients. Floating point only proposes intervals or integers.
"""

import argparse
import itertools
import math
import sys
from array import array
from multiprocessing import Pool
from pathlib import Path

T = 7
N = 324
M = 204
L = 48
W = T + N
HEIGHT = W + M
S = 10**9
BITS = 224
ONE = 2**BITS


class I:
    """Interval [a/ONE, b/ONE]. Division requires a positive denominator."""

    __slots__ = ("a", "b")

    def __init__(self, a, b):
        self.a = a
        self.b = b

    def __add__(self, y):
        if type(y) is int:
            return I(self.a + y * ONE, self.b + y * ONE)
        return I(self.a + y.a, self.b + y.b)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.b, -self.a)

    def __sub__(self, y):
        return self + -y

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        a, b = self.a, self.b
        if type(y) is int:
            return I(a * y, b * y) if y >= 0 else I(b * y, a * y)
        c, d = y.a, y.b
        p, q, r, s = a * c, a * d, b * c, b * d
        return I(min(p, q, r, s) >> BITS, (max(p, q, r, s) + ONE - 1) >> BITS)

    __rmul__ = __mul__

    def __truediv__(self, y):
        if type(y) is int:
            assert y > 0
            return I(self.a // y, -((-self.b) // y))
        assert y.b >= y.a > 0
        return self * I(ONE**2 // y.b, -((-(ONE**2)) // y.a))

    def __pow__(self, p):
        assert type(p) is int and p >= 0
        if p == 0:
            return unit
        if p == 1:
            return self
        x = self ** (p // 2)
        return x * x if p % 2 == 0 else x * x * self

    def sqrt(self):
        return I(math.isqrt(self.a << BITS), math.isqrt(self.b << BITS) + 1)

    def rounded(self):
        a, b = self.a * S, self.b * S
        m = (a + b + ONE) // (2 * ONE)
        assert (m - 1) * ONE < a <= b < (m + 1) * ONE
        return m


unit = I(ONE, ONE)


def atan(x):
    assert 0 <= x.a <= x.b and x.b * 4 <= ONE
    term = x
    ratio = -x * x
    v = term
    for j in range(1, 54):
        term = term * ratio
        v += term / (2 * j + 1)
    # First omitted power is 109, with (1/4)^109=2^-218.
    return v + I(-64, 64)


def acos(t):
    # Halve the angle twice, then use the tangent of half that angle.
    for _ in range(2):
        t = ((1 + t) / 2).sqrt()
    return 8 * atan(((1 - t) / (1 + t)).sqrt())


def legendre(n, x, q):
    # Fixed point with scale q. Each value has absolute error <= 3^n
    # in units 1/q, by the recurrence and |x/q|<=1.
    assert -q < x < q
    a, b = q, x
    for k in range(1, n):
        a, b = b, ((2 * k + 1) * x * b - k * a * q) // ((k + 1) * q)
    return a, b


def rule(n):
    q = 2**1024
    h = 2 ** (1024 - 380)
    err = 3**n
    last = -q
    for k in range(n):
        x = round(-math.cos(math.pi * (k + 0.75) / (n + 0.5)) * (2**50)) << (1024 - 50)
        for _ in range(14):
            a, b = legendre(n, x, q)
            step = b * (q * q - x * x) // (n * (q * a - x * b))
            x -= step
            if abs(step) < h // 8:
                break
        assert last < x - h < x + h < q
        last = x + h
        left = legendre(n, x - h, q)[1]
        right = legendre(n, x + h, q)[1]
        assert min(left, right) < -err and max(left, right) > err
        # The n disjoint brackets exhaust the roots. Enclose P_{n-1}
        # throughout the bracket using |P'_{n-1}| <= n^2.
        a = legendre(n, x, q)[0]
        u = I(x - h, x + h) / (q // ONE)
        e = h * n * n + err
        v = I(a - e, a + e) / (q // ONE)
        yield u, (2 * (1 - u * u)) / (n * n * v * v)


def initialise():
    global radii, lengths, weights, atom, constant, d, R, conversion
    data = [
        list(map(int, l.split()))
        for l in Path(__file__).with_name("data.txt").read_text().splitlines()
    ]
    d = data[0][0] * unit / 10**12
    R = 16 * unit / 5
    radii = [k * unit / 25 for k in data[1]]
    mass = [k * unit / 10**6 for k in data[2]]
    assert len(radii) == len(mass) == T
    atom = [(r * r, m / (r**14)) for r, m in zip(radii, mass)]
    lengths = [m / (d * r**15) for m, r in zip(mass, radii)]
    weights = {}
    index = 3
    for i in range(T):
        for j in range(i, T):
            assert len(data[index]) == T - j
            for k, value in enumerate(data[index], j):
                weights[i, j, k] = 1 + unit * value / 10**10
            index += 1
    assert index == len(data)
    for n, lo, hi in [(N, R, 9 * unit), (M, 9 * unit, 9 + R)]:
        for x, w in rule(n):
            radii.append(lo + (x + 1) * (hi - lo) / 2)
            lengths.append(w * (hi - lo) / 2)
    pi = 16 * atan(unit / 5) - 4 * atan(unit / 239)
    constant = 2**14 * unit / (math.comb(14, 7) * pi)
    # C_l^7 in the power basis, with C_l^7(1) as denominator.
    conversion = []
    for l in range(L):
        terms = []
        for j in range(l // 2 + 1):
            t = l - 2 * j
            c = (-1) ** j * 2**t * math.comb(l - j + 6, 6) * math.comb(l - j, j)
            terms.append((t, c))
        norm = math.comb(l + 13, 13)
        assert sum(c for t, c in terms) == norm
        conversion.append((norm, terms))


def cap(t):
    # All unnormalized moments of the cap through order L-1.
    z = 1 - t * t
    s = z.sqrt()
    m0 = acos(t)
    for k in range(1, 8):
        m0 = ((2 * k - 1) * m0 - t * s) / (2 * k)
        s *= z
    moments = [m0, s / 15]
    for j in range(2, L):
        s *= t
        moments.append((s + (j - 1) * moments[-2]) / (j + 14))
    return moments


def entry(i, j):
    x, y = radii[i], radii[j]
    v = x * y
    f = x * x + y * y
    t = (f - R * R) / (2 * v)
    if t.a >= ONE:
        return [0] * L
    assert -ONE < t.a <= t.b < ONE
    vals = [-d * a for a in cap(t)]
    for k, (a2, w) in enumerate(atom):
        t = (f - a2) / (2 * v)
        if t.a >= ONE:
            continue
        assert -ONE < t.a <= t.b < ONE
        z = 1 - t * t
        b = w * z**6 * z.sqrt() / v
        if max(i, j) < T:
            b *= weights[tuple(sorted((i, j, k)))]
        for l in range(L):
            vals[l] += b
            b *= t
    factor = constant * (lengths[i] * lengths[j] * v**15).sqrt()
    out = []
    for norm, terms in conversion:
        lo = hi = 0
        for t, c in terms:
            x = vals[t]
            if c >= 0:
                lo += c * x.a
                hi += c * x.b
            else:
                lo += c * x.b
                hi += c * x.a
        out.append((factor * I(lo, hi) / norm).rounded())
    return out


def row(i):
    out = array("q")
    for j in range(min(i + 1, W)):
        out.extend(entry(i, j))
    return i, out


def pack():
    return radii, lengths, weights, atom, constant, d, R, conversion


def unpack(info):
    global radii, lengths, weights, atom, constant, d, R, conversion
    radii, lengths, weights, atom, constant, d, R, conversion = info


def use(rows):
    global tensor
    tensor = rows


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def guess(a, c):
    # Approximate Cholesky solve in floating point. Only the integer output
    # will enter the proof. Matrices on input are both scaled by S.
    rows = []
    for i in range(N):
        line = []
        for j in range(i):
            line.append((a[i][j] - dot(line, rows[j])) / rows[j][j])
        line.append(math.sqrt(a[i][i] - dot(line, line)))
        rows.append(line)
    x = []
    for k in range(T):
        v = []
        for i in range(N):
            v.append((c[i][k] - dot(rows[i], v)) / rows[i][i])
        for i in reversed(range(N)):
            v[i] = (v[i] - sum(rows[j][i] * v[j] for j in range(i + 1, N))) / rows[i][i]
        x.append([round(S * t) for t in v])
    return x


def positive(a):
    assert a == [list(row) for row in zip(*a)]
    # Fraction-free Schur reduction with positive pivots.
    while a:
        p = a[0][0]
        assert p > 0
        a = [[p * v - c * row[0] for v, c in zip(row[1:], a[0][1:])] for row in a[1:]]


def test(ell):
    block = [list(line[ell::L]) for line in tensor]
    for i in range(W):
        block[i][i] += S
        block[i].extend(block[j][i] for j in range(i + 1, W))
    H = [r[:T] for r in block[:T]]
    c = [r[:T] for r in block[T:]]
    a = [r[T:] for r in block[T:]]
    X = guess(a, c)
    Ax = [[dot(row, x) for row in a] for x in X]
    B = list(zip(*c))
    residual = [[S * b - y for b, y in zip(col, image)] for col, image in zip(B, Ax)]
    pair = list(itertools.product(range(T), repeat=2))

    def prove(f):
        vals = [f(i, j, int(i == j)) for i, j in pair]
        positive([vals[i : i + T] for i in range(0, T * T, T)])

    prove(lambda i, j, e: S**2 * e - dot(X[i], X[j]))
    prove(lambda i, j, e: 9 * S**4 * e - 2500 * dot(residual[i], residual[j]))

    def margin(i, j, e):
        h = S**3 * H[i][j] - S**2 * (dot(B[i][:N], X[j]) + dot(X[i], B[j][:N]))
        h += S * dot(Ax[i][:N], X[j])
        return 600 * h - 4000 * dot(residual[i], residual[j]) - 3 * e * S**4

    prove(margin)
    return ell


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    initialise()
    print("Legendre nodes enclosed for orders", N, "and", M, flush=True)
    data = [None] * HEIGHT
    with Pool(args.workers, initializer=unpack, initargs=(pack(),)) as pool:
        for index, entries in pool.imap_unordered(row, range(HEIGHT)):
            data[index] = entries
    assert all(t is not None for t in data)
    print("All entries enclosed using integer intervals.", flush=True)
    with Pool(args.workers, initializer=use, initargs=(data,)) as pool:
        for ell in pool.imap(test, range(L)):
            if ell % 8 == 7:
                print("Verified through degree", ell, flush=True)
    print("PASS. First 48 degrees verified without external packages.")
