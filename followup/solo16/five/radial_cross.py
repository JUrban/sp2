"""Independent check via Sturm, ball arithmetic and local Taylor expansions."""

import json, sys
from pathlib import Path
from math import isqrt

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
from bridge_cross import polynomials, count, arb, arb_poly, ensure, num, sp, Q

one = arb_poly([1])
T = arb_poly([0, 1])
TWO = arb(2)
pi = arb.pi()


def ch(k):
    return arb_poly([int(c) for c in sp.Poly(sp.chebyshevt(k, x), x).all_coeffs()[::-1]])


x = sp.Symbol("x")


def convert(p):
    return arb_poly([num(c) for c in p.all_coeffs()[::-1]])


def check(w, j):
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
    U = sum(y * ch(2 * i)(T * (TWO / 3)) for i, y in enumerate(u[:-1]))
    V = sum(y * ch(i)(2 * T - 2) for i, y in enumerate(v[:-1]) if i != 1)

    def upper(n):
        return F(0) - g / 16 + n * h(4) + (65535 - n) * rho

    if not j:
        ensure(upper(0) < 0 and upper(1100) < 0)
    if j:
        ensure(g * (arb(10) / 159 - arb(1) / 16) > S * 300)
    # Check the full quadratic, with scalar terms restored.
    n0, n1 = [(1100, 2100), (2101, 2160)][j]
    ensure(n0 == w["n0"] and n1 == w["n1"])
    for n in range(n0, n1 + 1):
        a = upper(n) + n * (sum(w["b"]) + lam * (n - 1) + arb(j * S * 6 * (2160 - n)) / 3072)
        ensure(a < 300 * S * j)
    ensure(h(12) < 2 * u[-1])
    for m in range(2, 17):
        ensure(m * h(8) - rho < m * (m - 1) * (U(0) + 4 * (m - 2) * v[-1]))
    # Verify the bound on unused representatives using the squared radius.
    cells = count(one * rho, [-2 * F(4 * T)], [(0, -2)], Q(5), Q(8))
    f = F(32 - 8 * T)
    l = F(32 + 8 * T)
    for m in range(1, 141):
        cases = []
        if m <= 15:
            cases.append((Q(0) if m == 1 else Q(1, 2), Q(1), -1))
        if m > 15:
            if m <= 18:
                cases.append((Q(1, 2), Q(1, 2), -1))
            if m <= 21:
                cases.append((Q(2, 3), Q(2, 3), -1))
        if m <= 36:
            cases += [(Q(1), Q(1), 0), (Q(1), Q(3, 2), 1)]
        else:
            # Bisect the rank inequality directly.
            a, b = Q(1), Q(3, 2)
            for _ in range(26):
                c = (a + b) / 2
                if 15 * (m - 1) * c * c < (m - 15) * (4 + c) ** 2:
                    a = c
                else:
                    b = c
            cases.append((a, Q(3, 2), 1))
        for a, b, tag in cases:
            E = U + rho / (2 * m)
            if j:
                E -= arb(S * 6) / 4096 * (T**6 - 5 * T**4 + 4 * T**2)
                if tag:
                    E -= S // 1000
            c = V + tag * v[1]
            options = [(one * (m - 1), one)]
            if tag >= 0:
                if m < 17:
                    options.append((one * 0, one))
                else:
                    options.append(
                        (
                            m * (T + 4) ** 2 - 15 * (T + 4) ** 2 - 15 * (m - 1) * (T - 1) ** 2,
                            30 * T - 15,
                        )
                    )
            for r, d in options:
                # After the positive factor 2m times the codegree denominator.
                R = 2 * m * (d * E + r * c)
                cells += count(R, [-2 * d * f, -2 * m * d * l], [(-16, 4), (-16, -4)], a, b)
    print(n0, n1, "local expansion pieces", cells, flush=True)


def generation(z):
    p, h = polynomials(z)
    a = sp.Rational(4437, 500)
    ensure(h.eval(a) < 0 and h.count_roots(a, sp.oo) == 0 and pi**2 * 9 / 10 > num(a))
    ensure(p.eval(16) > 0 and p.count_roots(16, sp.oo) == 0)
    ensure(h.eval(0) > 0)
    k = (num(h.eval(0)) * (pi / 2) ** 8 * 5 / 159 - num(p.eval(0))) / (
        2 * arb(-8).exp() * num(p.eval(16))
    )
    ensure(k < 1540)
    print("Generation bound", k.str(22), flush=True)
    coefficients = [sp.Rational(255, 11264), sp.Rational(85, 384), sp.Rational(323, 704)]
    pol = [sp.gegenbauer(i, 7, x) / sp.gegenbauer(i, 7, 1) for i in (0, 2, 4, 6)]
    ensure(
        sp.expand(
            sum(y * u for y, u in zip(pol, [sp.Rational(1, 3072)] + coefficients))
            - x**2 * (x**2 - sp.Rational(1, 16)) * (x**2 - sp.Rational(1, 4))
        )
        == 0
    )
    t = 18 * x**2 / 5
    cf = sp.Matrix(4, 4, lambda i, j: sp.expand(pol[j]).coeff(x, 2 * i))
    d = cf.inv() * sp.Matrix(
        [sp.expand(t * (1 - t) * (1 - x * x)).coeff(x, 2 * i) for i in range(4)]
    )
    ensure(d[0] == sp.Rational(69, 800))
    ensure(sum(y * y / u for y, u in zip(d[1:], coefficients)) < 256)
    ensure((2101 * d[0]) ** 2 > 300000 * (sp.Rational(1, 16) + sp.Rational(256, 6000)))
    ensure(2101 - isqrt(300000) > 1540)


if __name__ == "__main__":
    generation(json.loads((here / "generate.json").read_text()))
    data = json.loads((Path(sys.argv[1]) if len(sys.argv) > 1 else here / "joint.json").read_text())
    ensure(len(data) == 2)
    for j, w in enumerate(data):
        check(w, j)
    print("Independent radial, pair and generation tests PASS")
