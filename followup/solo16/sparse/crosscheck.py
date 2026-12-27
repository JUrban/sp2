"""Independent check of the weighted certificates by exact fractional substitutions."""

from pathlib import Path
import sys, time, json
from math import comb, lcm, factorial as fac
from functools import lru_cache
from itertools import combinations_with_replacement
from fractions import Fraction

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cyclic"))
from cross import integers, cube, image, visit, map1
from partner_cross import Q, P, A, B, C, x, basis, quad, gram, spherical, univar, long_value, box
from even_check import need, positive_ray, polynomials

PI = Q(3141592653589793, 10**15)


def atan(n, k):
    return sum(Q((-1) ** j, (2 * j + 1) * n ** (2 * j + 1)) for j in range(k))


need(16 * atan(5, 14) - 4 * atan(239, 5) > PI)
need(16 * atan(5, 15) - 4 * atan(239, 4) < PI + Q(1, 10**14))


def ramp(t):
    return (19 - 16 * t) / 3


# On intervals at distance at most 1/2 from the half-integer i/2, use
# cos(2*pi*d) = (-1)^i cos(2*pi*(d-i/2)). Use a lower and upper Taylor
# approximation at the origin through even degrees 22 and 20.
@lru_cache(None)
def cost(i):
    m = 11 - (i % 2)
    U = Q(10**16)
    coeff = [int(U * (-1) ** (j + i) * (2 * PI) ** (2 * j) / fac(2 * j)) / U for j in range(m + 1)]
    a = x - Q(i, 2)
    return 1 - sum(q * a ** (2 * j) for j, q in enumerate(coeff)) + Q(1, 10**12)


def evalpoly(f, y):
    return sum(t * y**i for i, t in enumerate(f.coeffs()))


def extra(P0, kappa, r, s, a, c, p):
    d = 2 * (r + s - a)
    v = d * d
    t = r * s
    # T(d^2/t) with t^3 cleared
    T = (3 * v**3 - 15 * v**2 * t + 12 * v * t**2 - 4 * t**3) / 12288
    return (
        2 * P0 * ramp(r) * ramp(s) * 4**p * t ** (p - 3) * (t**3 * evalpoly(cost(c), d) + kappa * T)
    )


def check(label):
    start = time.time()
    data = json.loads(Path(__file__).with_name(label + ".json").read_text())
    name = "z" if label in "zkj" else label
    kappa = {"z": 3500, "k": 6000, "j": 2500}.get(label, 0)
    need(name == data["goal"] and data["harm"] == kappa and type(data["harm"]) == int)
    z, G, b = (data[j] for j in ("z", "G", "b"))
    tau = Q(data["tau"])
    e = data["taper"]
    t = data["tail"]
    price = data["price"]
    need(tau == Q(29, 100) and min(b) >= 0 and min(b[:3]) > 0)
    need(all(type(v) == int for v in z + b + [e, t, price]) and e == 1 and t == 2 and price > 0)
    k = len(G[0]) - 1
    p = len(G) - 1
    need(3 <= p <= 10 and k >= 1)
    for i, g in enumerate(G):
        need(
            len(g) == k + int(i == 0)
            and all(len(row) == len(g) and all(type(v) == int for v in row) for row in g)
        )
        gram(g)
    f, g = polynomials(z)
    scale = fac(len(z) + 6) // fac(7)
    if name != "h":
        need(g[0] > 0)
    print("Record", label, "degree", len(z) - 1, "p", p, "k", k, "harmonic weight", kappa)
    print(
        "Rays",
        positive_ray(g) if name != "h" else "-",
        positive_ray([-int(v) for v in P(f)(16 * (2 + tau) + x).numer().coeffs()]),
    )
    H = P(f)(16 * x) * Q(131070, scale)
    v = [(2 - x) ** e * r for r in basis(x, k, Q(1))]
    D = (sum(quad(g, v, v) for g in G[1:]) + quad(G[0], [1] + v, [1] + v) - G[0][0][0]) / 2
    energy = name in ("e", "z")

    Y = Q(19, 16)
    diag = {
        "n": -ramp(x),
        "h": 0,
        "r": ramp(x) * (x - 1),
        "e": 0,
        "z": kappa * (Q(16 * 15 * 12, 4096) - Q(1, 3072)) * ramp(x) ** 2,
    }[name]
    E = P([Q(8**i, fac(i)) for i in range(110)])
    err = Q(20**110, fac(110)) / (1 - Q(20, 111))

    def rad(q, l, r, HH=H):
        s = l + (r - l) * x
        u = q(s)
        return univar(u * E(s) - HH(s) - err * sum(abs(a) for a in u.coeffs()))

    def w(s):
        u = (2 - s) / tau
        return sum(
            comb(len(b) - 4, i) * v * u ** (len(b) - 4 - i) * (1 - u) ** i
            for i, v in enumerate(b[3:])
        )

    m_max = max(b[1], max(b[3:])) // b[2] + 1
    total = rad(b[1] * (1 - (x - 2) / tau) ** t, 2, 2 + tau)
    short = [(H, diag)]
    if name == "h":
        plus, minus = data["plus"], data["minus"]
        need(all(type(v) == int for v in plus + minus))
        need(len(plus) == len(minus) == len(z))
        fp, gp = polynomials(plus)
        fm, gm = polynomials(minus)
        need(gp[0] + gm[0] > 0)
        gap = Q(data["gap"])
        need(gap > 0)

        def shifted(p, r):
            return positive_ray([int(a) for a in p(r + x).numer().coeffs()])

        print(
            "Shift spectra",
            positive_ray([a + b for a, b in zip(gp, gm)]),
            shifted(P(gp) - P(gm), PI**2 * gap),
        )
        print("Majorants", shifted(P(f) - P(fp), 32), shifted(P(f) - P(fm), 32))
        short = [
            (P(arr)(16 * x) * Q(131070, scale), -2 * i * ramp(x)) for i, arr in enumerate((fp, fm))
        ]
    for H1, d1 in short:
        total += rad(b[0] - D - price * d1, 1, Y, H1) + rad(b[0] - D, Y, 2 - tau, H1)
        for m in range(1 + m_max):
            h = b[0] + comb(m, 2) * b[2]
            need(h >= m * b[1])
            total += rad(h - D - m * w(x), 2 - tau, 2, H1)
    print("Radial tests", m_max, "cells", total, flush=True)
    K = spherical(G, k, Q(1))
    # Long pairs. Coordinate C reverses the angular interval used in verify.py.
    # A,B are excesses in units of tau for the charged test.
    for active in [False, True] if energy else [False]:
        lo = Q(0) if active or not energy else (Y - 1) / tau
        hi = (Y - 1) / tau if active else 1 / tau
        for charged in [False, True]:
            u = min(hi, 1) if charged else hi
            r = 1 + tau * (lo + (u - lo) * A)
            s = 1 + tau * u * B
            h = r + s - 2
            a = 2 + h * (1 - C)
            l = -K.compose(r, s, a)
            if active or charged:
                l *= ((2 - r) * (2 - s)) ** e
            if active:
                # 0 <= 2(r+s-a) <= 3/4
                l -= extra(price, kappa, r, s, a, 1, p)
            if not charged:
                print("All pairs", active, box(l), flush=True)
            else:
                l -= (
                    b[2]
                    * (4 * r * s) ** p
                    * ((1 - (h / tau) * (1 - C)) * (1 - (h / tau) * (1 + C))) ** t
                )
                t0 = integers(l)
                d = max(map(int, l.degrees()))
                c = image(cube(d, [(t0, 1)], t0[0]), [map1(d, 0, 1, 1)] * 3)
                print(
                    "Charged pairs",
                    active,
                    visit(c, [lo, Q(0), Q(0)], [u, u, Q(1)], "L"),
                    flush=True,
                )
    angular = -K * C**p * ((2 - A) * (2 - B)) ** e
    den = (4 * A * B * C) ** p
    S = integers(angular + angular.compose(B, C, A) + angular.compose(C, A, B))
    W = integers(den * w(C) * (1 - (2 * A + 2 * B - C - 2) / tau) ** t)

    @lru_cache(None)
    def radial(low, high, index):
        poly = long_value(H, Q(low, 48), Q(high, 48))
        y = (48 * (2 * (A + B) - C) - low) / (high - low)
        a, b = integers(-den * evalpoly(poly, y))
        if index == 2:
            return a, b
        return a, {((k, j, i) if index == 0 else (i, k, j)): v for (i, j, k), v in b.items()}

    @lru_cache(None)
    def cosine(i, c):
        U, V, W = [A, B, C]
        if i == 0:
            U, W = W, U
        if i == 1:
            V, W = W, V
        return integers(-(W**p) * extra(price, kappa, U, V, W, c, p))

    # A nonuniform partition at the twelfths, with one additional cut at 19/16.
    a = sorted([*range(48, 97, 4), 57])
    cuts = list(zip(a, a[1:]))
    cnt = 0
    for num, idx in enumerate(combinations_with_replacement(cuts, 3), 1):
        low, high = zip(*idx)
        terms = [S]
        for i in range(3):
            j, k = [v for v in range(3) if v != i]
            l = 2 * (low[j] + low[k]) - high[i]
            h = 2 * (high[j] + high[k]) - low[i]
            terms.append(radial(l, h, i))
            if i < 2:
                need(l >= 48 * (2 + tau))
            if energy and max(high[j], high[k]) <= 57:
                a0 = 2 * (low[j] + low[k] - high[i])
                a1 = 2 * (high[j] + high[k] - low[i])
                c = (a0 + a1 + 24) // 48
                need(max(abs(a0 - 24 * c), abs(a1 - 24 * c)) <= 24)
                terms.append(cosine(i, c))
        charge = l < 48 * (2 + tau)
        more = terms + [W] if charge else terms
        unit = lcm(*(D for D, a in more))
        d = max(max(key) for D, a in more for key in a)
        maps = [map1(d, l, h, 48) for l, h in idx]

        def make(items):
            return image(cube(d, [(a, 1) for a in items], unit), maps)

        V = make(terms)
        U = None if not charge else V + make([W])
        lo = [Q(i, 48) for i in low]
        hi = [Q(i, 48) for i in high]
        cnt += visit(V, lo, hi, "T", 2 + tau, U)
        if num % 100 == 0:
            print("Progress", num, cnt, round(time.time() - start, 1), flush=True)
    print("Triangles", num, "cells", cnt, "PASS", label)


if __name__ == "__main__":
    for name in sys.argv[1:] or list("nrezk"):
        check(name)
