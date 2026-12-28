"""Independent check by exact interpolation at rational parameters, using python-flint."""

from flint import fmpq as Q, fmpq_mat as Matrix, fmpz_mat, fmpq_poly as Poly, ctx
from math import comb
from itertools import product
from functools import lru_cache
from pathlib import Path
import json

ctx.prec = 100
ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Enable assertions")
data = json.loads((ROOT / "factors.json").read_text())
n, q, den = data["n"], data["q"], data["den"]
p = Poly([Q(z, 10**9) for z in data["p"]])
x = Poly([0, 1])
L = data["lower"]
assert min(data["p"]) >= 0 and 32 * p(2) > L


class Test:
    def __init__(self, l, blocks):
        self.r = l
        self.a = []
        for i, b in enumerate(blocks):
            assert fmpz_mat(b).transpose() == fmpz_mat(b)
            for k in range(1, len(b) + 1):
                assert fmpz_mat([r[:k] for r in b[:k]]).det() > 0
            if i == 0:
                self.cost = Q(b[0][0], den)
                self.linear = [Q(2 * u, den) for u in b[0][1:]]
                b = [r[1:] for r in b[1:]]
            self.a.append(Matrix(b) / den)
        self.n = len(self.a)
        self.k = max(g.nrows() for g in self.a)
        self.d = max(j + 2 * g.nrows() - 2 for j, g in enumerate(self.a))

    @lru_cache(None)
    def factors(self, m, b2):
        # T_i((m+sqrt(b2))*2/r-1) = P_i + Q_i sqrt(b2)
        A = 2 * m / self.r - 1
        B = Q(2, self.r)
        u = [Q(1), A]
        v = [Q(0), B]
        for j in range(2, self.k):
            u.append(2 * (A * u[j - 1] + B * b2 * v[j - 1]) - u[j - 2])
            v.append(2 * (B * u[j - 1] + A * v[j - 1]) - v[j - 2])
        out = []
        for g in self.a:
            k = g.nrows()
            h = Matrix([u[:k]])
            a = (h * g * h.transpose())[0, 0]
            if b2:
                h = Matrix([v[:k]])
                a -= b2 * (h * g * h.transpose())[0, 0]
            out.append(a)
        return u, out

    def val(self, m, b2, d):
        # Explicit homogeneous Gegenbauer polynomial in the raw product and the squared norms.
        dot = m - d / 2
        y = m * m - b2
        _, coefs = self.factors(m, b2)
        tot = 0
        for j, c in enumerate(coefs):
            s = 0
            for i in range(j // 2 + 1):
                s += (-y) ** i * (2 * dot) ** (j - 2 * i) * comb(6 + j - i, 6) * comb(j - i, i)
            tot += c * s / (comb(j + 13, j) * self.r**j)
        return tot

    @lru_cache(None)
    def mark(self, t):
        u, _ = self.factors(t, Q(0))
        return sum(a * b for a, b in zip(u, self.linear)) - self.val(t, Q(0), Q(0))


@lru_cache(None)
def nodes(n):
    return [Q(i, n) for i in range(n + 1)] if n else [Q(0)]


@lru_cache(None)
def inv(n):
    return Matrix(
        [[comb(n, k) * t**k * (1 - t) ** (n - k) for k in range(n + 1)] for t in nodes(n)]
    ).inv()


def grid(degs, evaluate):
    a, b, c = degs
    v = [evaluate(*t) for t in product(nodes(a), nodes(b), nodes(c))]
    for j in degs:
        mat = Matrix(j + 1, len(v) // (j + 1), v)
        v = (inv(j) * mat).transpose().entries()
    assert min(v) > 0
    return len(v)


def mix(u, v, t):
    return (1 - t) * u + t * v


def sub(l, r, n):
    for i in range(n):
        yield mix(l, r, Q(i, n)), mix(l, r, Q(i + 1, n))


def run():
    f = Test(4, data["f"])
    g = Test(3, data["g"])
    assert g.cost <= 1 and L - f.cost > Q(2007, 10)
    assert f.d == 13 and g.d == 11
    tot = 0
    for l, r in sub(0, 4, 2 * n):

        def calc(u, v, w):
            s = mix(l, r, u)
            return f.mark(s) - p(4 - s)

        tot += grid((f.d, 0, 0), calc)
    for d in range(4, 17, 2):
        parts = (list(sub(Q(d, 4), 2, n)) if d < 8 else []) + list(sub(max(Q(d, 4), 2), 4, n))
        for l, r in parts:

            def low(u, v, w):
                m = mix(l, r, u)
                b2 = min(m, 4 - m) ** 2 * v
                return (g.mark(m - 1) if d == 4 else 0) - f.val(m, b2, Q(d))

            tot += grid((f.d, f.d // 2, 0), low)
    for l, r in sub(1, Q(3, 2), n):
        for l1, r1 in [(l, r), (3 * l - Q(3, 2), 3 * r - Q(3, 2))]:
            for t0, t1 in sub(0, 1, q):

                def high(u, v, w):
                    m = mix(l1, r1, u)
                    b2 = min(m, 3 - m) ** 2 * v
                    return -g.val(m, b2, 4 * (1 + (m - 1) * mix(t0, t1, w)))

                tot += grid((g.d, g.d // 2, g.n - 1), high)
    print("verified matrix positivity and", tot, "strict Bernstein coefficients")


def projected(kappa):
    path = ROOT / "short" if kappa else ROOT
    last = {"V": Q(0), "B": Q(1, 2) if kappa else Q(0)}
    count = 0
    for row in (path / "moments.txt").read_text().splitlines():
        tag, a, b, *r = row.split()
        l, h = Q(int(a), 10**6), Q(int(b), 10**6)
        assert l == last[tag] and h > l
        last[tag] = h

        def dot(t, w):
            assert len(t) == len(w)
            return sum(Q(int(v), 10**10) * x for v, x in zip(t, w))

        r = list(map(int, r))
        if tag == "B":
            count += compare(l, h, 4, r, kappa)
            assert 4 - h * h > kappa
            val = p(4 - h * h) + dot(r, [2160, 540, 360, 360])
        else:
            assert tag == "V"
            count += compare(l, h, 2, r[:3], kappa) + compare(l, h, 4, r[3:], kappa)
            val = min(
                dot(r, [16, 2, 4 * t, 1920, 480, 336 - 96 * t, 360 - 240 * t])
                for t in (Q(1, 16), Q(1))
            )
        assert val > L
    assert all(t * t >= 2 for t in last.values())
    print("verified at cutoff", kappa, "with", count, "polynomial tests")


def compare(lo, hi, s, r, kappa):
    b = Q(2) if s == 4 else Q(1414214, 10**6)
    if lo > 0:
        b = min(b, Q(s, 2) / lo)
    endpoints = [[4 - s - t * t + sign * 2 * t * x for t in (lo, hi)] for sign in (-1, 1)]
    cuts = {Q(0), b}
    for l, h in endpoints:
        for j in (l - kappa, h - kappa, l - h):
            if j[1] and 0 < -j[0] / j[1] < b:
                cuts.add(-j[0] / j[1])
    cuts = sorted(cuts)
    v = Poly([Q(z, 10**10) for z in r])(x * x)

    def lower(u):
        z = -v
        for l, h in endpoints:
            j = min((l, h), key=lambda f: f(u))
            if j(u) > kappa or (not kappa and lo == 0 and l.is_zero() and h(u) > 0):
                z += p(j)
        return z

    for u in cuts:
        assert lower(u)(u) > 0
    for l, h in zip(cuts, cuts[1:]):
        f = lower((l + h) / 2)
        assert f(l) > 0 and f(h) > 0
        roots = f.complex_roots()
        assert sum(u for z, u in roots) == f.degree()
        for z, _ in roots:
            assert 0 not in z.imag or z.real < l or z.real > h
    return len(cuts) - 1


if __name__ == "__main__":
    run()
    projected(Q(0))
    projected(Q(1, 40))
