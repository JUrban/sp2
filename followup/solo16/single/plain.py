"""Stand-alone exact arithmetic check for single.pdf. No optimizer or packages.

Run Python 3.10+ without -O. Place the three JSON files beside this script.
"""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, factorial as fac, lcm, gcd
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Enable assertions")


def read(name):
    return json.loads(Path(__file__).with_name(name + ".json").read_text())


def ints(v):
    assert all(type(a) is int for a in v)


def atan(q, n):
    return sum(Q((-1) ** i, (2 * i + 1) * q ** (2 * i + 1)) for i in range(n))


PI = Q("3.141592653589793")
EPS = Q(1, 10**15)
assert PI < 16 * atan(5, 14) - 4 * atan(239, 5) < 16 * atan(5, 15) - 4 * atan(239, 4) < PI + EPS

# Three-variable polynomials with integer coefficients over a common denominator.
zero = (0, 0, 0)


class Poly:
    def __init__(self, a, b=1):
        assert type(b) is int and b > 0
        self.a = a
        self.b = b

    def __add__(self, q):
        if not isinstance(q, Poly):
            q = constant(q)
        d = lcm(self.b, q.b)
        l = d // self.b
        r = d // q.b
        a = self.a.copy() if l == 1 else {k: v * l for k, v in self.a.items()}
        for k, v in q.a.items():
            a[k] = a.get(k, 0) + v * r
        return Poly(a, d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.a.items()}, self.b)

    def __sub__(self, q):
        return self + (-q)

    def __rsub__(self, q):
        return q + (-self)

    def __mul__(self, q):
        if not isinstance(q, Poly):
            assert isinstance(q, (int, Q))
            return Poly({k: v * q.numerator for k, v in self.a.items()}, self.b * q.denominator)
        a = {}
        for (i, j, k), v in self.a.items():
            if v:
                for (u, w, t), c in q.a.items():
                    pos = (i + u, j + w, k + t)
                    a[pos] = a.get(pos, 0) + v * c
        return Poly(a, self.b * q.b)

    __rmul__ = __mul__

    def __truediv__(self, q):
        return self * Q(1, q)

    def __pow__(self, n):
        assert type(n) is int and n >= 0
        p = constant(1)
        for i in range(n):
            p = p * self
        return p

    def at(self, i, j=0, k=0):
        return Q(self.a.get((i, j, k), 0), self.b)

    def coeffs(self):
        assert all(j == k == 0 for (i, j, k) in self.a)
        return [self.at(i) for i in range(1 + max((i for i, j, k in self.a), default=0))]

    def __call__(self, t):
        out = 0
        for c in reversed(self.coeffs()):
            out = out * t + c
        return out

    def reduce(self):
        g = gcd(self.b, *self.a.values())
        return Poly({k: v // g for k, v in self.a.items() if v}, self.b // g)

    def permute(self, i, j, k):
        return Poly({(key[i], key[j], key[k]): v for key, v in self.a.items()}, self.b)


def constant(q):
    assert isinstance(q, (Q, int))
    return Poly({zero: q.numerator}, q.denominator)


def poly(v):
    d = lcm(*(c.denominator for c in v))
    return Poly({(i, 0, 0): c.numerator * (d // c.denominator) for i, c in enumerate(v)}, d)


X, Y, Z = [Poly({pos: 1}) for pos in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]]


def nonnegative(p, l=0, h=None):
    """Descartes test. For a finite interval substitute (l+h*t)/(1+t).
    On the ray substitute l+32*t. Clear denominators. Recursively split
    the nonnegative ray at one, reversing the coefficients on [0,1]."""
    c = p.coeffs()
    n = len(c) - 1
    d = lcm(*(t.denominator for t in c))
    a = [t.numerator * (d // t.denominator) for t in c]
    m = lcm(l.denominator, h.denominator if h is not None else 1)
    u = int(l * m)
    v = 32 * m if h is None else int((h - l) * m)
    b = [
        sum(a[j] * comb(j, i) * u ** (j - i) * m ** (n - j) for j in range(i, n + 1)) * v**i
        for i in range(n + 1)
    ]
    if h is not None:
        b = [sum(b[j] * comb(n - j, i - j) for j in range(i + 1)) for i in range(n + 1)]

    def plus_one(t):
        return [sum(t[j] * comb(j, i) for j in range(i, n + 1)) for i in range(n + 1)]

    def go(t, depth):
        if min(t) >= 0:
            return 1
        assert t[0] >= 0 and t[-1] >= 0 and depth < 180, ("sign", l, h, depth)
        return go(plus_one(t), depth + 1) + go(plus_one(t[::-1]), depth + 1)

    return go(b, 0)


def fourier(z):
    """Laguerre recurrence. Each list uses a common positive scale."""
    ints(z)
    p = constant(1)
    q = constant(0)
    a = b = constant(0)
    for i, c in enumerate(z):
        a += c * p
        b += (-1) ** i * c * p
        p, q = (((2 * i + 8 - X) * p - i * q) / (8 + i)).reduce(), p
    return a.reduce(), b.reduce()


def scalar_tests():
    r = read("roots")
    assert len(r) == 26
    a, b = fourier(r)
    assert a(0) > 0 and a(6) > 0 and b(0) > 0
    assert all(a(6 * i) <= 0 for i in range(2, 100))
    assert (2 * PI / 3) ** 8 * b(0) > 8 * (a(0) + Q(3, 2) * a(6))
    assert sum(Q(3**i, fac(i)) for i in range(12)) > 20
    print("Root test", nonnegative(-a, 600), nonnegative(b))
    doc = read("far")
    assert len(doc["z"]) == 20 and doc["scale"] == 10**5
    p, q = fourier(doc["z"])
    assert q(0) > 0 and ((PI + EPS) / 2) ** 8 * q(0) * Q(5, 159) - p(0) < 1610 * 10**5
    # Compare exp(-t) times p(t) with the linear ramp at t in [16,19].
    a = poly([Q((-1) ** j, 2**j * fac(j)) for j in range(95)])
    rhs = (19 - X) * Q(10**5, 6)
    print(
        "Shift test",
        nonnegative(-q, 4 * PI**2 / 5),
        nonnegative(p, 19),
        nonnegative(p * a - rhs, 16, 19),
        nonnegative(p * (a - X**94 / (2**94 * fac(94))) - rhs, 16, 19),
    )


def zonal(j):
    # Coefficient definition of C_j^7(t)/C_j^7(1).
    return sum(
        Q(
            (-1) ** i * fac(j + 6 - i) * 2 ** (j - 2 * i),
            fac(6) * fac(i) * fac(j - 2 * i) * comb(j + 13, j),
        )
        * X ** (j - 2 * i)
        for i in range(j // 2 + 1)
    )


def projections():
    al = [Q(255, 11264), Q(85, 384), Q(323, 704)]
    U = [poly([zonal(2 * j).at(2 * i) / 4**i for i in range(j + 1)]) for j in range(4)]
    T = sum(p * b for p, b in zip(U, [Q(1, 3072), *al]))
    assert not (T - 4 * X * (4 * X - 1) * (4 * X - 4) / 4096).reduce().a

    def cs(p):
        c = []
        for j in range(3, -1, -1):
            t = p.at(j) / U[j].at(j)
            p -= t * U[j]
            c.insert(0, t)
        assert not p.reduce().a
        return c[0], sum(q * q / a for q, a in zip(c[1:], al))

    u, v = cs(3 * X * (1 - 4 * X / 5) * (1 - X / 4))
    assert u == Q(13, 40) and v < 50**2
    assert 32 * (PI + EPS) ** 2 * Q(3, 64) < 15 and 4 * (PI + EPS) ** 2 * Q(4, 5) < 36
    cos = poly([Q((-4) ** j, fac(2 * j)) * PI ** (2 * j) for j in range(23)])
    for lo, hi, c in [
        (Q(1, 16), Q(1, 8), "0 19.73 -65"),
        (Q(1, 8), Q(3, 8), "-.001 11.28 -21.2 7.39"),
        (Q(3, 8), Q(4, 5), "-.001 7.21 -11.43 2.89"),
    ]:
        p = poly(list(map(Q, c.split())))
        if p.at(0):
            nonnegative(1 - cos - p - 4 * EPS, 0, 4 * hi)
        else:
            assert 2 * PI**2 >= p.at(1) and Q(2, 3) * (PI + EPS) ** 4 <= -p.at(2)
        q = poly([i * v for i, v in enumerate(p.coeffs())][1:])
        for t, h in [(lo, hi - lo), (hi, lo - hi)]:
            v = p(t * X)
            for w in (v, v + X * q(t * X) * h / 3):
                u, m = cs(w)
                assert u >= Q(13, 50) and m <= 110**2
                assert (25 + Q(8500, 19) * (u - Q(13, 50))) ** 2 >= m
    print("All projected cubics and cosine minorants verified")


def budgets():
    # Complete the square in z, then in n. Z here denotes R.
    D = Q(3, 2) * (X - 2360) ** 2 + 6000 * Y**2 + 18000 * Z - 350000
    assert 3 * (2360 - 1870) ** 2 > 700000 and 20 * 18000 > 350000
    assert 1870 > 1610 + 5 * 20 and 2 * (1870 - 1610) > 1870 * Q(13, 50)
    assert Q(398, 25) ** 2 > 253
    for f in [13 * X / 50 - 25 * Y - 6 * Z, 9 * X / 20 - 110 * Y - 6 * Z]:
        for g in [X - 1610 - 5 * Z, 13 * X / 40 - 50 * Y - 8 * Z]:
            p = (D + f * g).reduce()
            for i in [1, 0]:
                v = [
                    Poly(
                        {
                            tuple(t if h != i else 0 for h, t in enumerate(k)): a
                            for k, a in p.a.items()
                            if k[i] == j
                        },
                        p.b,
                    )
                    for j in range(3)
                ]
                assert max(k[i] for k in p.a) == 2 and len(v[2].a) == 1 and v[2].at(0) > 0
                p = (v[0] - v[1] ** 2 / (4 * v[2].at(0))).reduce()
            assert p.at(0) > 0 and min(p.a.values()) >= 0
            print("Quadratic floors", *[int(p.at(0, 0, i)) for i in range(3)])


tau = Q(29, 100)
delta = Q(3, 16)
N = 65535
price = 3 * 10**11
degree = 5


def positive_matrix(M):
    assert [list(c) for c in zip(*M)] == M
    for v in M:
        ints(v)
    # Symmetric elimination over the rationals.
    while M:
        d = M[0][0]
        assert d > 0
        M = [[p - Q(r[0] * t, d) for p, t in zip(r[1:], M[0][1:])] for r in M[1:]]


def bilinear(M, v, w):
    return sum(a * sum(t * b for b, t in zip(w, r)) for a, r in zip(v, M))


def basis(t):
    x = 2 * t - 3
    a = [constant(1), x]
    for j in range(4):
        a.append(2 * x * a[-1] - a[-2])
    return a


def ramp(t):
    return (19 - 16 * t) / 3


def weight(c, t):
    v = 1 + (t - 2) / tau
    return sum(a * comb(3, j) * v**j * (1 - v) ** (3 - j) for j, a in enumerate(c))


def matrices_radial():
    data = read("cyclic")
    z, G, b = data["z"], data["G"], data["b"]
    assert data["price"] == price and data["scale"] == 10**14
    assert Q(data["tau"]) == tau and data["taper"] == 1 and data["tail"] == 2
    assert len(z) == 46 and len(G) == 6 and len(b) == 7
    ints(b)
    assert min(b) >= 0
    B, w, h, *c = b
    for i, m in enumerate(G):
        assert len(m) == (6 if i else 7)
        positive_matrix(m)
    P, F = fourier(z)
    assert F(0) > 0
    for D, limit in [(16, 343328), (Q(398, 25), -49000)]:
        u = N * (P(0) + B - (PI / 2) ** 8 * F(0) / D) + Q(G[0][0][0], 2)
        assert u / price + Q(3, 2) * 2360**2 < limit
    print("Cyclic Gram blocks and objectives verified")
    print("Cyclic rays", nonnegative(F), nonnegative(-P, 16 * (2 + tau)), flush=True)
    H = 2 * N * P(16 * X)
    v = [(2 - X) * p for p in basis(X)]
    K = bilinear(G[0], [1] + v, [1] + v) - G[0][0][0] + sum(bilinear(g, v, v) for g in G[1:])
    E = poly([Q(8**j, fac(j)) for j in range(97)])
    err = Q(19**97, fac(97)) / (1 - Q(19, 98))
    assert 8 * (2 + tau) < 19

    def rad(u, l, r):
        # To bound u*exp(8s)-H use both endpoints of the exponential enclosure.
        p = u * E - H
        return nonnegative(p, l, r) + nonnegative(p + err * u, l, r)

    diag = 6000 * Q(2159, 3072) * ramp(X) ** 2 + 18015 * ramp(X) * (X - 1)
    diag += Q(3, 2) * ramp(X) ** 2 - 7080 * ramp(X)
    cells = rad(B - K / 2 - price * diag, 1, 1 + delta)
    cells += rad(B - K / 2, 1 + delta, 2 - tau)
    cells += rad(w * (1 - (X - 2) / tau) ** 2, 2, 2 + tau)
    a = (tau / (2 + tau)) ** 2
    assert 1 > 16 * a and 16 * (1 - a) < 22 * (1 - 16 * a)
    for m in range(22):
        assert m * w - h * comb(m, 2) <= B
        cells += rad(B - K / 2 - m * weight(c, X) + comb(m, 2) * h, 2 - tau, 2)
    print("Cyclic radial cells", cells, flush=True)
    M = [[row[-6:] for row in g[-6:]] for g in G]
    return M, H.reduce(), h, c


# Exact maps of trivariate polynomials to the nonnegative octant.
try:
    from math import sumprod
except ImportError:

    def sumprod(a, b):
        return sum(x * y for x, y in zip(a, b))


@lru_cache(None)
def transform(d, l, h):
    """Rows for power coefficients of (1+t)^d p((l+h*t)/(1+t))."""
    m = lcm(l.denominator, h.denominator)
    u, v = int(l * m), int(h * m)
    return [
        [
            m ** (d - j)
            * sum(
                comb(j, k) * comb(d - j, i - k) * u ** (j - k) * v**k for k in range(min(i, j) + 1)
            )
            for j in range(d + 1)
        ]
        for i in range(d + 1)
    ]


@lru_cache(None)
def cuts(d):
    # t -> t/(2+t) and t -> 1+2t.
    return [
        [
            [(comb(d - j, i - j) * 2 ** (d - i) if i >= j else 0) for j in range(d + 1)]
            for i in range(d + 1)
        ],
        [[comb(j, i) * 2**i for j in range(d + 1)] for i in range(d + 1)],
    ]


def multiply(v, shape, axis, m):
    """Each fiber in direction axis is a column for the matrix m."""
    a, b, c = shape
    width = [b * c, c, 1][axis]
    length = shape[axis]
    step = length * width
    w = []
    for base in range(0, len(v), step):
        cols = list(zip(*(v[t : t + width] for t in range(base, base + step, width))))
        for row in m:
            w.extend(sumprod(row, col) for col in cols)
    return w


def array(polys, l, h):
    shape = tuple(max(max(k[i] for k in f.a) for f in polys) + 1 for i in range(3))
    a, b, c = shape
    out = []
    for f in polys:
        assert f.b > 0
        v = [0] * (a * b * c)
        for (i, j, k), t in f.a.items():
            v[(i * b + j) * c + k] = t
        for axis, n in enumerate(shape):
            v = multiply(v, shape, axis, transform(n - 1, l[axis], h[axis]))
        out.append(v)
    return shape, out


def cells(shape, forms, l, h, kind, depth=0):
    # A second polynomial (if present) allows a rebate only below the cutoff.
    if kind == "long" and (l[0] + l[1] - 2) * (1 + l[2]) >= tau:
        return 1
    if len(forms) == 2:
        if 2 * (h[0] + h[1]) - l[2] <= 2 + tau:
            forms = forms[1:]
        elif 2 * (l[0] + l[1]) - h[2] >= 2 + tau:
            forms = forms[:1]
    if min(forms[0]) >= 0:
        return 1
    assert depth < 110, ("refine", kind, l, h)
    axis = depth % 3
    split = (l[axis] + h[axis]) * Q(1, 2)
    a = l.copy()
    b = h.copy()
    a[axis] = b[axis] = split
    return sum(
        cells(shape, [multiply(v, shape, axis, m) for v in forms], x, y, kind, depth + 1)
        for m, (x, y) in zip(cuts(shape[axis] - 1), [(l, b), (a, h)])
    )


def box(polys, l, h, kind):
    shape, forms = array(polys, l, h)
    return cells(shape, forms, l, h, kind)


def angle(M, t, taper):
    """(X Y)^5 K, with pairwise cosine t/sqrt(X Y)."""
    T = basis(X)
    U = basis(Y)
    p = constant(0)
    for i, g in enumerate(M):
        a = zonal(2 * i)
        p += bilinear(g, T, U) * sum(
            a.at(2 * j) * t ** (2 * j) * (X * Y) ** (degree - j) for j in range(i + 1)
        )
    if taper:
        p *= (2 - X) * (2 - Y)
    return p.reduce()


def extra(d, k):
    """Majorize (XY)^5 lambda L2 for |d-k/2| <= 3/4.
    The half-integer shift changes the sign of the cosine for odd k."""
    n = 11 - (k % 2)
    U = 10**16
    co = [Q(int(U * (-1) ** (j + k) * (2 * PI) ** (2 * j) / fac(2 * j)), U) for j in range(n + 1)]
    f = 1 + Q(1, 10**12) - poly(co)((d - Q(k, 2)) ** 2)
    assert 2 * EPS + Q(n + 1, U) < Q(1, 10**12)
    rs = X * Y
    a = d * d
    t = a * (a - rs) * (a - 4 * rs) / 4096 - rs**3 / 3072
    return (
        2 * price * ramp(X) * ramp(Y) * rs ** (degree - 3) * ((f + Q(3, 2)) * rs**3 + 6000 * t)
    ).reduce()


def long_pairs(M, gamma):
    # v ranges over [0,1] and the two outputs are 2+(r+s-2)(1 +/- v).
    t = (X + Y - 2) * Z
    rebate = (
        gamma
        * (X * Y) ** degree
        * ((1 - (X + Y - 2) * (1 - Z) / tau) * (1 - (X + Y - 2) * (1 + Z) / tau)) ** 2
    )
    bare = angle(M, t / 2, False)
    tapered = bare * (2 - X) * (2 - Y)
    # Symmetry lets the first input exceed the support in the inactive case.
    for active in (False, True):
        for charged in (False, True):
            b = delta if active else (tau if charged else 1)
            l = [1 if active else 1 + delta, 1, 0]
            h = [1 + b, 1 + b, 1]
            p = -(tapered if charged or active else bare)
            if active:
                assert 4 * delta <= 1
                p -= extra(2 * t, 1)
            if charged:
                p -= rebate
            total = box([p.reduce()], l, h, "long" if charged else "box")
            print("Long pairs", active, charged, total, flush=True)


def upper_series(x, n):
    s = sum(x**j / fac(j) for j in range(n))
    assert 0 <= x < n + 1 and isinstance(x, Q)
    return s, s + x**n / fac(n) / (1 - x / (n + 1))


def majorant(H, l, r):
    # Approximate H(s)*exp(-8s) at s=m+h*t, |t|<=1.
    m = (l + r) / 2
    h = (r - l) / 2
    assert 2 <= l < r <= 7 and h <= Q(5, 16)
    a, b = upper_series(8 * m, 180)
    c, e = upper_series(8 * h, 41)
    p = H(m + h * X)
    norm = sum(abs(x) for x in p.coeffs())
    # exp(-8m) in [1/b,1/a]. The second tail bounds the absolute
    # remainder in exp(-8h*t). Truncate the polynomial coefficients
    # to integers with an allowance of one per term.
    err = norm * ((1 / a - 1 / b) * e + (e - c) / a)
    q = p * poly([(-8 * h) ** j / fac(j) for j in range(41)])
    v = [int(x / a) for x in q.coeffs()]
    v[0] += len(v) + int(err) + 1
    while v[-1] == 0:
        v.pop()
    return poly(v)((2 * (X + Y) - Z - m) / h).reduce()


def triangles(M, H, c):
    # X,Y,Z are the side parameters. Each interval has width at most 1/8.
    den = (X * Y * Z) ** degree
    angle0 = -angle(M, (X + Y - Z) / 2, True) * Z**degree
    base = (angle0 + angle0.permute(1, 2, 0) + angle0.permute(2, 0, 1)).reduce()
    bonus = (den * weight(c, Z) * (1 - (2 * (X + Y) - Z - 2) / tau) ** 2).reduce()

    @lru_cache(None)
    def radial(l, h):
        return (-den * majorant(H, l, h)).reduce()

    @lru_cache(None)
    def penalty(k):
        return (-(Z**degree) * extra(2 * (X + Y - Z), k)).reduce()

    x = sorted([1 + Q(i, 8) for i in range(9)] + [1 + delta])
    grid = list(zip(x, x[1:]))
    count = 0
    for num, idx in enumerate(combinations_with_replacement(grid, 3), 1):
        l, h = map(list, zip(*idx))
        p = base
        for i, j, k in [(1, 2, 0), (2, 0, 1), (0, 1, 2)]:
            # Build the term with side k as output, then rotate variables.
            low = 2 * (l[i] + l[j]) - h[k]
            high = 2 * (h[i] + h[j]) - l[k]
            assert k == 2 or low >= 2 + tau
            if low < 2 + tau:
                assert l[k] < 2 and h[k] >= 2 - tau
            q = radial(low, high)
            if max(h[i], h[j]) <= 1 + delta:
                u = 2 * (l[i] + l[j] - h[k])
                v = 2 * (h[i] + h[j] - l[k])
                mid = round(u + v)
                assert max(abs(2 * u - mid), abs(2 * v - mid)) <= Q(3, 2)
                q += penalty(mid)
            else:
                assert max(l[i], l[j]) >= 1 + delta
            p += q.permute(*[(i, j, k).index(t) for t in range(3)])
        # Only the last term can need the allowance. On the charged
        # part of a crossing box, Z >= 4-(2+tau)=2-tau automatically.
        polys = [p.reduce()]
        if low < 2 + tau:
            polys.append((p + bonus).reduce())
        count += box(polys, l, h, "triangle")
        if num % 25 == 0:
            print("Triangles", num, count, flush=True)
    assert num == comb(11, 3)
    print("Triangle boxes", num, "cells", count)


def main():
    scalar_tests()
    projections()
    budgets()
    M, H, gamma, c = matrices_radial()
    long_pairs(M, gamma)
    triangles(M, H, c)
    print("All arithmetic tests in single.pdf passed")


if __name__ == "__main__":
    main()
