"""Rational tests of the matrix, objective, Fourier and single-line conditions."""

from pathlib import Path
import json
import sys
import hashlib
from fractions import Fraction
from math import comb, factorial
from functools import lru_cache

from flint import fmpq as Q, fmpq_poly as P, fmpz_mat

N = 65535
X = P([0, 1])


def check(cond, *why):
    if not cond:
        raise ArithmeticError(*why)


def frac(s):
    v = Fraction(s)
    return Q(v.numerator, v.denominator)


def posray(p, depth=0):
    """p nonnegative on the nonnegative ray by positive coefficients and bisection."""
    v = p.numer().coeffs()
    if not v or min(v) >= 0:
        return 1
    check(depth < 220 and v[0] >= 0 and v[-1] > 0, "ray undecided", depth)
    a = P(v[::-1])(2 * X + 1)
    return posray(a, depth + 1) + posray(p(2 * X + 1), depth + 1)


def zonal(p):
    z = [1 + 0 * X, X]
    for j in range(1, 2 * p):
        z.append(((2 * j + 14) * X * z[-1] - j * z[-2]) / (j + 14))
    return [P(f.coeffs()[::2]) for f in z[::2]]


def cheb(t, k):
    z = [1 + 0 * t, t]
    for j in range(2, k):
        z.append(2 * t * z[-1] - z[-2])
    return z[:k]


def series(z, m):
    """Normalized associated Laguerre series in dimension 2m. Return both signs."""
    a, b = P([]), 1 + 0 * X
    f = g = P([])
    for j, c in enumerate(z):
        f += c * b
        g += (-1) ** j * c * b
        a, b = b, ((2 * j + m - X) * b - j * a) / (j + m)
    return f, g


def physical_fourier(z, a):
    check(len(z) == len(a) + 1 and len(z) > 1)
    p, _ = series(z, 8)
    A, Aq = series(a, 10)
    r = list(z)
    for j, c in enumerate(a):
        u = Q(c, 256 * comb(j + 9, 9))
        for i in range(j + 1):
            r[i] += 8 * u * comb(i + 7, 7)
        r[j + 1] -= (j + 1) * u * comb(j + 8, 7)
    D, Dq = series(r, 8)
    check(D == p + X * A / 256, "connection identity")
    return p(16 * X), A(16 * X), [Dq - (16 * q - 1) * X * Aq / 256 for q in (0, 1)]


def gram(M, n):
    check(len(M) == n and all(len(row) == n for row in M))
    check(all(type(a) is int for row in M for a in row))
    m = fmpz_mat(M)
    check(m == m.transpose(), "asymmetric")
    for j in range(1, n + 1):
        check(fmpz_mat([r[:j] for r in M[:j]]).det() > 0, "minor", j)


def bilinear(M, v, w):
    return sum(a * sum(b * s for b, s in zip(r, w)) for a, r in zip(v, M))


def pi_lower():
    atan = lambda p, n: sum(Q((-1) ** j, (2 * j + 1) * p ** (2 * j + 1)) for j in range(n))
    return 16 * atan(5, 20) - 4 * atan(239, 7)


class Input:
    def __init__(self, path):
        b = Path(path).read_bytes()
        print("Input", hashlib.sha256(b).hexdigest(), flush=True)
        o = json.loads(b)
        self.lo = frac(o["low"])
        self.hi = frac(o["high"])
        self.tau = frac(o["tau"])
        check(0 < self.lo <= self.hi <= Q(1, 4) and 0 < self.tau <= Q(3, 10))
        self.r = [Q(1), 1 - self.hi / 4]
        self.T = [2 - self.hi / 2, 2 - self.hi / 4]
        self.width = [self.T[i] - self.r[i] for i in range(2)]
        self.scale = o["scale"]
        check(type(self.scale) is int and self.scale > 0)
        self.G = o["grams"]
        self.p = len(self.G) - 1
        self.Z = zonal(self.p)
        self.k = len(self.G[0]) // 2
        check(self.p > 0 and self.k > 0)
        self.extra = []
        g = 0
        for M in self.G:
            a = len(M) - 2 * self.k
            check(a in (0, 1))
            self.extra.append(a)
            if a:
                g += M[0][0]
            gram(M, 2 * self.k + a)
        for key in ["radial", "axial", "prices"]:
            check(len(o[key]) == 2 and all(type(a) is int for row in o[key] for a in row))
        self.pr = o["prices"]
        for B, w, gamma, *v in self.pr:
            check(len(v) > 0 and min(B, w, *v) >= 0 and gamma > 0)
        self.P, self.A, self.F = zip(
            *(physical_fourier(z, a) for z, a in zip(o["radial"], o["axial"]))
        )
        self.H = [v * (2 * N) for v in self.P]
        U = self.F[0][0][0] + self.F[1][0][0]
        check(U > 0)
        c = self.P[0][0] + Q(g + 2 * (32767 * self.pr[0][0] + 32768 * self.pr[1][0]), 2 * N)
        self.ratio = 512 * c / (factorial(8) * U)
        self.gap = pi_lower() ** 8 / (16 * factorial(8)) - self.ratio
        print(
            "Range",
            self.lo,
            self.hi,
            "ratio",
            self.ratio,
            "approx",
            float(self.ratio),
            "gap",
            float(self.gap),
            flush=True,
        )

    def rays(self):
        for i in range(2):
            for q in range(2):
                check(self.F[i][q][0] == self.F[i][0][0])
                n = posray(self.F[0][q] + (-1) ** i * self.F[1][q])
                print("Frequency", i, q, n, flush=True)
            print(
                "Long axial and radial",
                i,
                posray(-self.A[i](X + self.T[i])),
                posray(-self.P[i](X + self.T[i] + self.tau)),
                flush=True,
            )

    def basis(self, i, s, taper=True):
        t = (s - self.r[i]) / self.width[i]
        return [v * (1 - t) if taper else v for v in cheb(2 * t - 1, self.k)]

    def idx(self, j, i):
        l = self.extra[j] + i * self.k
        return slice(l, l + self.k)

    def block(self, j, i, h):
        return [row[self.idx(j, h)] for row in self.G[j][self.idx(j, i)]]

    def diagonal(self, i):
        v = self.basis(i, X)
        R = [P([]) for _ in range(self.p + 1)]
        for j, M in enumerate(self.G):
            R[0] += bilinear(self.block(j, i, i), v, v) / 2
            if self.extra[j]:
                c = sum(a * y for a, y in zip(M[0][self.idx(j, i)], v))
                for l, z in enumerate(self.Z[j].coeffs()):
                    R[l] += z * c
        while len(R) > 1 and not R[-1]:
            R.pop()
        return R

    def charge(self, i, s):
        u = 1 + (s - self.T[i]) / self.tau
        c = [0] + self.pr[i][3:]
        d = len(c) - 1
        return sum(a * comb(d, l) * u**l * (1 - u) ** (d - l) for l, a in enumerate(c))

    def singles(self):
        for i in range(2):
            B, w, gamma, *v = self.pr[i]
            n = 1 + max(w, *v) // gamma
            check(n <= 500, "unusually many prices", n)
            for m in range(n + 1):
                check(m * w - comb(m, 2) * gamma <= B, "long count", m)
            active = self.T[i] - self.tau
            H = self.H[i]
            R = self.diagonal(i)
            R = [-p for p in R]
            R[0] += B
            for j in range(len(R), 2):
                R.append(P([]))
            Y = [H, 2 * N * X * self.A[i]] + [P([])] * (len(R) - 2)
            cells = expbound(
                [w * (1 - (X - self.T[i]) / self.tau) ** 2], [H], self.T[i], self.T[i] + self.tau
            )
            if i == 0:
                cells += expbound(R, Y, self.r[i], active)
            else:
                start = active
                for beta in sorted({self.lo, self.hi}):
                    end = Q(round(10**8 * (1 + float(beta) ** 0.5 / 2) ** 2), 10**8)
                    l = 1 - beta / 4
                    check(self.r[i] <= l < end <= active)
                    start = min(start, end)
                    # q=t (s-l)^2 / (s beta), clear s^n
                    f = [((X - l) ** 2 / beta) ** j * X ** (len(R) - 1 - j) for j in range(len(R))]
                    cells += expbound(
                        [p * h for p, h in zip(R, f)], [p * h for p, h in zip(Y, f)], l, end
                    )
                cells += expbound(R, Y, start, active)
            for m in range(n + 1):
                s = R[0] - m * self.charge(i, X) + comb(m, 2) * gamma
                cells += expbound([s] + R[1:], Y, active, self.T[i])
            print("Single-line tests", i, "count through", n, "terminal cells", cells, flush=True)


def split(a):
    n = len(a)
    out = a.copy()
    front, back = a.copy(), a.copy()
    for i in range(n):
        front[i] = out[0]
        back[n - i - 1] = out[-1]
        out = (out[:-1] + out[1:]) // 2
    return front, back


def visit(a, depth=0):
    import numpy as np

    if a.min() >= 0:
        return 1
    check(
        depth < 100 and a[:: max(1, len(a) - 1), :: max(1, a.shape[1] - 1)].min() >= 0,
        "single box",
        depth,
    )
    d = max((0, 1), key=lambda j: np.abs(np.diff(a, axis=j)).max(initial=0))
    return sum(visit(b, depth + 1) for b in split(a.swapaxes(d, 0)))


def rect(rows, l, h):
    """Polynomial in radial variable with a list of height-power coefficients."""
    import numpy as np

    d = len(rows) - 1
    n = max(p.degree() for p in rows)
    check(n >= 0 and 0 < l < h)
    c = [comb(n, k) for k in range(n + 1)]
    vals = []
    for i in range(d + 1):
        p = sum(rows[k] * Q(comb(i, k), comb(d, k)) for k in range(i + 1))
        a = p(l + (h - l) * X)
        rev = P([a[k] for k in range(n, -1, -1)])(1 + X)
        vals.extend(rev[n - k] / c[k] for k in range(n + 1))
    top = max(map(abs, vals))
    check(top > 0)
    # Exact downward rounding in common units. The signed integer additions,
    # subtractions and downward halving below stay in the 64-bit range.
    unit = Q(2**58) / top
    v = [(u * unit).floor() for u in vals]
    return visit(np.array(v, dtype=np.int64).reshape((d + 1, n + 1)))


@lru_cache(None)
def exponential():
    p = P([Q(8**j, factorial(j)) for j in range(111)])
    eps = Q(19**111, factorial(111)) / (1 - Q(19, 112))
    return p, eps


def expbound(prices, ray, l, h):
    check(8 * h < 19 and len(prices) == len(ray))
    E, eps = exponential()
    return sum(rect([a * e - b for a, b in zip(prices, ray)], l, h) for e in [E, E + eps])


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("Pass at least one certificate")
    for path in sys.argv[1:]:
        inp = Input(path)
        inp.rays()
        inp.singles()
        check(inp.gap > 0)
        print("Scalar conditions passed", flush=True)
