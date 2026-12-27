"""Exact proof test for lattice kissing."""

from flint import fmpq as Q, fmpq_mpoly_ctx as Context, fmpz_mat
import math, json, sys, subprocess, tempfile
from pathlib import Path

ctx = Context.get(("x", "y", "z"))
x, y, z = ctx.gens()
one = ctx.constant(1)


def require(cond, *v):
    if not cond:
        raise ArithmeticError(*v)


def zonal(d, m, a, b):
    # b^(j/2) P_j(a/sqrt(b)), 0 <= j <= m
    w = [one, a]
    for j in range(1, m):
        w.append(((2 * j + d - 2) * a * w[-1] - j * b * w[-2]) * Q(1, j + d - 2))
    return w


def cheb(t, m):
    v = [one, t]
    while len(v) <= m:
        v.append(2 * t * v[-1] - v[-2])
    return v


def gram(v, H, w):
    return sum(a * sum(b * c for b, c in zip(row, w)) for a, row in zip(v, H))


def pd(H):
    for i in range(1, len(H) + 1):
        require(fmpz_mat([r[:i] for r in H[:i]]).det() > 0, "bad minor", i)


class Test:
    n_required = 2161

    def __init__(self, w):
        self.n = n = w["n"]
        self.r = r = w["r"]
        self.M = M = w["M"]
        self.b = b = w["b"]
        require(
            n == self.n_required
            and 2 <= r <= 12
            and len(b) == 3
            and all(type(i) is int and i >= 0 for i in b)
        )
        require(len(M) == 5)
        for H, m in zip(M, [r + 1, r, r + 2, r, r + 1]):
            require(
                len(H) == m and all(len(row) == m and all(type(i) is int for i in row) for row in H)
            )
            require(H == [list(row) for row in zip(*H)])
            pd(H)
        self.prepare()
        require(self.q.is_constant() and self.q(0, 0, 0) > 0, "q")

    def prepare(self):
        r, n = self.r, self.n
        a = cheb(0 * one, 2 * r)[::2]
        d = cheb(one * Q(1, 2), 2 * r)[::2]
        self.mean = [(855 * c + 1024 * e + 280) * Q(1, 2159) for c, e in zip(a[1:], d[1:])] + [
            one * Q(280, 2159)
        ]
        self.special = [4 * e - 3 * c for c, e in zip(a, d)]
        self.q = one * 0
        q = ((n - 2) * self.F((one, one, -one), (1, 1, 1)) + self.diag(one, 1)) * Q(1, n - 3)
        self.q = q

    def u(self, t, i):
        v = cheb(t, 2 * self.r)
        u0 = [c - f for c, f in zip(v[2::2] + [one * i], self.mean)]
        u1 = v[1::2] if not i else [one * 0] * self.r
        u2 = v[::2] + [one * i]
        return [u0, u1, u2, u1, self.special if i else v[::2]]

    def diag(self, a, i):
        phi = self.u(a, i)
        d = 1 - a * a * Q(1, 4)
        h = zonal(16, 6, a * Q(1, 2), one)
        A = sum(gram(v, H, v) * d**j for j, (H, v) in enumerate(zip(self.M, phi)))
        return A + sum(b * (p + Q(1, self.n - 1)) for b, p in zip(self.b, h[2::2])) + i * self.q

    def F(self, T, tags):
        U = [self.u(a, i) for a, i in zip(T, tags)]
        f = 0
        for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            a, b, c = T[i], T[j], T[k]
            v = (1 - a * a * Q(1, 4)) * (1 - b * b * Q(1, 4))
            h = zonal(15, 4, c * Q(1, 2) - a * b * Q(1, 4), v)
            f += sum(p * gram(l, M, r) for p, l, M, r in zip(h, U[i], self.M, U[j]))
        return f * Q(1, 3)

    def C(self, a, b, c, k=0):
        # k contacts, in the first k entries
        T = (a, b, c)
        tags = tuple(int(i < k) for i in range(3))
        return self.F(T, tags) + sum(self.diag(t, i) for t, i in zip(T, tags)) * Q(
            1, 3 * (self.n - 2)
        )

    def polys(self):
        C = self.C
        require((C(one, one, -one, 3) - self.q).is_zero(), "exception")
        g = -C(x, y, z)
        a = -(C(one, x, -y, 1) + C(one, x, x + y, 1) + C(one, y, x + y, 1))
        b = -(2 * C(one, x, x - 1, 1) + C(one, one, x, 2) + C(one, one, 1 - x, 2))
        h = -(C(one, one, one, 3) + 3 * C(one, one, 0 * one, 2))
        return g, a, b, h

    def build(self):
        g, a, b, h = self.polys()
        require(h.is_constant() and h(0, 0, 0) > 0, "endpoint")
        print("Five Gram tests, extra triangle and two-contact endpoint pass", flush=True)
        return g, a, b


def regions(poly):
    g, a, b = poly
    o = (0, 0, 0)
    d = (0, 0, 1)
    e = (0, 1, 1)
    f = (1, 1, 1)
    h = (Q(1, 2), Q(1, 2), 1)
    k = (Q(2, 3),) * 3
    r = g.compose(x, y, -z)
    return [
        (g, (o, d, e, f)),
        (r, (o, d, e, h)),
        (r, (o, e, h, k)),
        (a, (o, (0, 1, 0), (Q(1, 2), Q(1, 2), 0))),
        (b, (o, (Q(1, 2), 0, 0))),
    ]


def encode(p, V, local=False):
    # Homogeneous power coefficients times multi-index factorials.
    d = int(p.total_degree())
    m = len(V)
    hom = Context.get(("a", "b", "c", "s"))
    P = hom.from_dict({i + (d - sum(i),): c for i, c in p.to_dict().items()})
    U = Context.get(("v", m)).gens()
    F = [sum(u * t[j] for u, t in zip(U, V)) for j in range(3)]
    H = P.compose(*F, sum(U))
    coef = {i: c * math.prod(math.factorial(k) for k in i) for i, c in H.to_dict().items()}
    require(all(sum(i) == d for i in coef))
    top = max(abs(c) for c in coef.values())
    require(top > 0)

    def ix(m, d):
        if m == 1:
            yield (d,)
            return
        for i in range(d + 1):
            for j in ix(m - 1, d - i):
                yield (i,) + j

    total = math.comb(m + d - 1, d)
    yield f"{m} {d} {total}"
    for i in ix(m, d):
        t = Q(2**60) * coef.get(i, 0) / top
        b = int(t.numerator) // int(t.denominator)
        yield " ".join(map(str, i + (b,)))
    if not local:
        for v in V:
            yield " ".join(str(float(t)) for t in v)


def run(src):
    c = Test(json.loads(src.read_text()))
    root = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as d:
        exe = Path(d) / "simplex"
        subprocess.run(["c++", "-std=c++20", "-O3", root / "simplex.cc", "-o", exe], check=True)
        for i, (p, v) in enumerate(regions(c.build())):
            txt = "\n".join(encode(p, v)) + "\n"
            print("Region", i, "terms", len(p), flush=True)
            subprocess.run([exe], input=txt, text=True, check=True)
    print("PASS")


if __name__ == "__main__":
    run(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("lattice16.json"))
