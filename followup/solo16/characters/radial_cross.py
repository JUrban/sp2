"""Independent check via Sturm, ball arithmetic and local Taylor expansions."""

import json, sys
from pathlib import Path
from math import isqrt

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
from bridge_cross import polynomials, count, exponential_bound, arb, arb_poly, ensure, num, sp, Q

one = arb_poly([1])
T = arb_poly([0, 1])
TWO = arb(2)
pi = arb.pi()


def ch(k):
    return arb_poly([int(c) for c in sp.Poly(sp.chebyshevt(k, x), x).all_coeffs()[::-1]])


x = sp.Symbol("x")


def convert(p):
    return arb_poly([num(c) for c in p.all_coeffs()[::-1]])


def check(w, j, beta):
    top = 2 - beta / 2
    xi = arb(w["xi"])
    P, H = polynomials(w["z"])
    ensure(H.eval(0) > 0 and H.count_roots(0, sp.oo) == 0)
    ensure(P.eval(32) < 0 and P.count_roots(32, sp.oo) == 0)
    print("Both Sturm tests pass", flush=True)
    F = convert(P)

    def h(s):
        return TWO * arb(-2 * s).exp() * F(4 * s)

    g = (pi / 2) ** 8 * num(H.eval(0))
    u, v = w["u"], w["v"]
    rho = arb(w["rho"])
    lam = arb(w["lam"])
    S = 10**20
    ensure(rho >= 0)
    U = sum(y * ch(2 * i)(T * (1 / num(top))) for i, y in enumerate(u[:-1]))
    V = sum(y * ch(i)((T - 1) * (1 / num(top - 1))) for i, y in enumerate(v[:-1]) if i != 1)

    def upper(n):
        return F(0) - g / 16 + n * h(4) + (65535 - n) * rho

    if not j:
        ensure(upper(0) < 0 and upper(1100) < 0)
    if j:
        ensure(g * (arb(5) / 79 - arb(1) / 16) > S * 424)
    # Check the full quadratic, with scalar terms restored.
    n0, n1 = [(1100, 2020), (2021, 2160)][j]
    ensure(n0 == w["n0"] and n1 == w["n1"])
    for n in range(n0, n1 + 1):
        a = upper(n) + n * (sum(w["b"]) + lam * (n - 1) + arb(j * S * 6 * (2160 - n)) / 3072)
        ensure(a < 424 * S * j)
    ensure(h(12) < 2 * u[-1])
    for m in range(2, 17):
        ensure(m * h(8) - rho < m * (m - 1) * (U(0) + 4 * (m - 2) * v[-1]))
    # Verify the bound on unused representatives using the squared radius.
    cells = count(one * rho, [-2 * F(4 * T)], [(0, -2)], 4 + beta, Q(8))
    f = F(32 - 8 * T)
    l = F(32 + 8 * T)

    # For each rank inequality recursively cover the t range. At each
    # node discard impossible cases or verify both affine endpoints.
    def cover(m, a, b, tag, kind):
        E = U + rho / (2 * m) - xi * (T - num(Q(4, 3))) * (m - 1)
        if j:
            E -= arb(S * 6) / 4096 * (T**6 - 5 * T**4 + 4 * T**2)
            if tag:
                E -= S // 1000
        C = V + tag * v[1] + xi * (T - num(Q(4, 3)))
        mult = 2 * m
        topc = Q(m - 1)
        if kind == "free":
            sizes = [(m + i) // 15 for i in range(15)]
            ensure(sum(sizes) == m)
            topc = Q(m * m - sum(s * s for s in sizes), m)
        den = 15 * num(beta) * (2 * T - num(beta))
        low = (m - 15) * (4 + T) ** 2 - 15 * (m - 1) * (T - num(beta)) ** 2

        def infeasible(t):
            return (m - 15) * (4 + t) ** 2 > 15 * (topc * t * t + (m - 1 - topc) * (t - beta) ** 2)

        def pack(c, d):
            return (mult * (E * d + C * c), [-2 * d * f, -mult * d * l], [(-16, 4), (-16, -4)])

        up = pack(one * num(topc), one)
        zero = pack(0 * one, one)
        rank = pack(low, den)
        if kind == "clique":
            return count(*up, a, b)

        def walk(a, b, dep):
            if infeasible(a) and infeasible(b):
                return 0
            if exponential_bound(*up, a, b) > 0 and (
                exponential_bound(*zero, a, b) > 0 or exponential_bound(*rank, a, b) > 0
            ):
                return 1
            ensure(dep < 45, "unresolved", m, a, b, tag, kind)
            mid = (a + b) / 2
            return walk(a, mid, dep + 1) + walk(mid, b, dep + 1)

        return walk(a, b, 0)

    for m in range(1, 16):
        cells += cover(m, Q(0) if m == 1 else beta / 2, beta, -1, "clique")
    for d in (4, 6, 8, 10):
        y = Q(4, d)
        if y < beta / 2:
            continue
        cap = (15 * ((1 + d) ** 2 - 1)) // ((1 + d) ** 2 - 15)
        if d == 4:
            for m in range(1, cap + 1):
                cells += cover(m, y, y, 0, "integer")
        else:
            for m in range(16, cap + 1):
                cells += cover(m, y, y, -1, "clique")
    p = (top / (4 + top)) ** 2
    for m in range(1, 1 + int((1 - p) / (Q(1, 85) - p / 15))):
        cells += cover(m, beta, Q(1), -1, "free")
        cells += cover(m, Q(1), top, 1, "free")
    print(n0, n1, "local expansion pieces", cells, flush=True)


def generation(d):
    z = json.loads((here / f"index{d}.json").read_text())
    p, h = polynomials(z)
    r = sp.Rational(13, 20) if d == 3 else sp.Rational(19, 20)
    a = sp.Rational(493, 50) * r
    ensure(h.eval(a) < 0 and h.count_roots(a, sp.oo) == 0 and pi**2 * num(r) > num(a))
    ensure(p.eval(16) > 0 and p.count_roots(16, sp.oo) == 0)
    ensure(h.eval(0) > 0)
    for i in range(2, d + 1):
        k = (num(h.eval(0)) * (pi / 2) ** 8 * 5 / (79 * i) - num(p.eval(0))) / (
            2 * arb(-8).exp() * num(p.eval(16))
        )
        ensure(k < 2021 if d != i else k < 2021 - isqrt(424000 if i == 3 else 282666))
        print("Index", i, "radial bound", k.str(22), flush=True)


def moments():
    coefficients = [sp.Rational(255, 11264), sp.Rational(85, 384), sp.Rational(323, 704)]
    pol = [sp.gegenbauer(i, 7, x) / sp.gegenbauer(i, 7, 1) for i in (0, 2, 4, 6)]
    ensure(
        sp.expand(
            sum(y * u for y, u in zip(pol, [sp.Rational(1, 3072)] + coefficients))
            - x**2 * (x**2 - sp.Rational(1, 16)) * (x**2 - sp.Rational(1, 4))
        )
        == 0
    )
    r = sp.Symbol("r")
    cf = sp.Matrix(4, 4, lambda i, j: sp.expand(pol[j]).coeff(x, 2 * i))

    def pos(f, var, a, b):
        g = sp.Poly(f, var, domain=sp.QQ)
        ensure(g.eval(a) > 0 and g.count_roots(a, b) == 0)

    for half in [True, False]:
        t = 4 * r * x * x
        if half:
            p = sp.Rational(224, 39) * t * (1 - t) * (1 - 2 * t / 7)
            factor = sp.Rational(3, 2)
            for i in range(4):
                ensure(p.subs(x**2, i * i / (16 * r)) <= i % 2)
        else:
            t = 4 * x * x
            p = sp.Rational(79, 25) * t * (1 - 13 * t / 20) * (1 - t / 4)
            factor = sp.Rational(1)
            pos(1 - p, x, 0, 1)
        d = cf.inv() * sp.Matrix([sp.expand(p).coeff(x, 2 * i) for i in range(4)])
        for f in (
            d[0],
            (2021 * d[0]) ** 2
            - 424000 * (1 / factor + sum(y * y / u for y, u in zip(d[1:], coefficients)) / 6000),
        ):
            pos(f, r, sp.Rational(13, 20), sp.Rational(19, 20))


if __name__ == "__main__":
    moments()
    for d in (2, 3):
        generation(d)
    data = json.loads((Path(sys.argv[1]) if len(sys.argv) > 1 else here / "joint.json").read_text())
    beta = Q(*data["beta"])
    ensure(Q(7, 10) <= beta < 1 and len(data["records"]) == 2)
    for j, w in enumerate(data["records"]):
        check(w, j, beta)
    print("Independent radial, pair and support tests PASS")
