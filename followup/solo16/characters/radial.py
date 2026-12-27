"""Exact rational radial, codegree, and objective checks for the character argument."""

import sys, json
from math import factorial as fac, sqrt, floor
from pathlib import Path
from flint import fmpq as Q, fmpq_poly as P, fmpz_poly as I
from functools import lru_cache

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent))
from even_check import need, polynomials, positive_ray, evaluate
from bridge_check import affine, negexp, PI

S = 10**20
t = P([0, 1])
T = Q(3, 2)
D = t**2 * (t**2 - 1) * (t**2 - 4) / 4096


def rat(x):
    return Q(x.numerator, x.denominator)


@lru_cache(None)
def kernel(d):
    return I([fac(d) // fac(i) for i in range(d + 1)])


def positive(f, l, r, tag, depth=0):
    """Bernstein coefficients by convolution. Constant positive factors omitted."""
    if l == r:
        need(f(l) > 0, tag, l, float(f(l) / S))
        return 1
    a = f(l + (r - l) * t).numer()
    d = a.degree()
    need(d >= 0, "zero polynomial")
    h = I([a[i] * fac(d - i) for i in range(d + 1)]) * kernel(d)
    if all(h[i] > 0 for i in range(d + 1)):
        return 1
    need(depth < 40 and h[0] > 0 and h[d] > 0, tag, l, r, float(f(l) / S), float(f(r) / S))
    m = (l + r) * Q(1, 2)
    return positive(f, l, m, tag, depth + 1) + positive(f, m, r, tag, depth + 1)


def cheb(x, n):
    a = [t**0, x]
    while len(a) < n:
        a.append(2 * x * a[-1] - a[-2])
    return a[:n]


def upper(m):
    # Ordered edge count in a complete balanced 15-partite graph, divided by m.
    a, b = divmod(m, 15)
    return m - 1 - Q(15 * a * (a - 1) + 2 * a * b, m)


def types(beta, T):
    # left, right, multiplicity, sign in V, codegree numerator and denominator
    yield Q(0), beta / 2, 1, -1, 0, 1
    for m in range(1, 16):
        yield beta / 2, beta, m, -1, m - 1, 1
    for x, k in ((Q(2, 5), 16), (Q(1, 2), 18), (Q(2, 3), 21)):
        if x >= beta / 2:
            for m in range(16, k + 1):
                yield x, x, m, -1, m - 1, 1
    # Degree-four zonal bound, using the common upper bound 33/113.
    p = Q(33, 113) ** 2
    need(T / (4 + T) <= Q(33, 113) and (1 - p) / (Q(1, 85) - p / 15) < 161)
    for m in range(1, 161):
        C = upper(m)
        R = (m - 15) * (4 + t) ** 2 / 15 - (m - 1) * (t - beta) ** 2
        e = beta * (2 * t - beta)
        if m <= 36:
            yield Q(1), Q(1), m, 0, m - 1, 1
            if m > 1:
                if R(1) > 0:
                    yield Q(1), Q(1), m, 0, R, e
                else:
                    yield Q(1), Q(1), m, 0, 0, 1
        # A feasible parameter has R/e <= C. F is concave, so positive
        # values at two endpoints exclude the entire closed interval.
        F = R - C * e
        need(F[2] < 0)
        start = beta
        if F(start) > 0:
            if F(T) > 0:
                continue
            u = T
            for _ in range(26):
                h = (start + u) / 2
                if F(h) > 0:
                    start = h
                else:
                    u = h
            need(start >= beta and F(start) > 0)
        # Both zero and R/e are valid lower bounds, so any switching point works.
        v = sqrt(max(0, m - 15) / (15 * max(m - 1, 1)))
        split = Q(floor(1.0e6 * (float(beta) + 4 * v) / (1.0 - v)), 10**6)
        for l, r, s in [(start, Q(1), -1), (max(start, Q(1)), T, 1)]:
            if r < l:
                continue
            yield l, r, m, s, C, 1
            if m > 1:
                if l <= split:
                    yield l, min(r, split), m, s, R, e
                if split <= r:
                    yield max(l, split), r, m, s, 0, 1


def check(rec, cost, beta):
    T = 2 - beta / 2
    xi = rec["xi"]
    need(type(xi) is int and Q(7, 10) <= beta < 1)
    a, b = ((1100, 2100), (2101, 2160))[cost]
    need((rec["n0"], rec["n1"]) == (a, b))
    u, v, z = rec["u"], rec["v"], rec["z"]
    rho, lam = rec["rho"], rec["lam"]
    need(rho >= 0 and all(type(i) is int for i in u + v + z + rec["b"] + [rho, lam]))
    p, h = polynomials(z)
    den = fac(7 + len(z) - 1) // fac(7)
    need(h[0] > 0)
    print(
        a,
        b,
        "ray covers",
        positive_ray(h),
        positive_ray(affine([-x for x in p], 32, 1)),
        flush=True,
    )
    f0 = Q(p[0], den)
    g0 = Q(h[0], den) * (rat(PI) / 2) ** 8

    def H(m):
        return max(rat(e) * 2 * evaluate(p, 4 * m) / den for e in negexp(2 * m))

    h4, h8, h12 = H(4), H(8), H(12)
    C = f0 - g0 / 16 + 65535 * rho
    raw = lambda n: C + n * (h4 - rho)
    k = 6 * cost
    A = lambda n: raw(n) + n * (sum(rec["b"]) + lam * (n - 1) + Q(k * (2160 - n) * S, 3072))
    if not cost:
        need(raw(0) < 0 and raw(1100) < 0, "naive bound")
    else:
        need(g0 > 510 * 1264 * S, "dual mass")
    mx, n = max((A(i), i) for i in range(a, b + 1))
    print("upper at", n, float(mx / S), "dual mass lower", float(g0 / S))
    need(mx < 510 * cost * S, "objective")
    # Radius 4 and 8 classes.
    U = sum(i * j for i, j in zip(u[:-1], cheb(t / T, 2 * len(u))[::2]))
    need(u[-1] > h12 / 2, "contact")
    for j in range(2, 17):
        need(U(0) + 4 * (j - 2) * v[-1] > (j * h8 - rho) / (j * (j - 1)), "orthogonal", j)
    lo, hi = map(rat, negexp(16))
    need(lo > 0)
    em = lo * P([Q((-4) ** j, fac(j)) for j in range(52)])
    q = P([Q(4**j, fac(j)) for j in range(51)])
    ep = [lo * q, hi * (q + Q(2 * 4**51, fac(51)) * t**51)]
    plus = 2 * P(p)(32 + 8 * t) * em / den
    minus = [2 * P(p)(32 - 8 * t) * f / den for f in ep]
    leaves = sum(positive(rho - f, Q(0), T, "rho") for f in minus)
    V = cheb((t - 1) / (T - 1), len(v) - 1)
    V[1] = 0 * t
    base = sum(i * j for i, j in zip(v[:-1], V))
    tested = 0
    for l, r, m, s, c, e in types(beta, T):
        W = cost * S * (Q(int(s != 0), 1000) + 6 * D)
        R = e * (U - W - plus / 2) + (base + s * v[1]) * c - xi * (t - Q(4, 3)) * (e * (m - 1) - c)
        for f in minus:
            leaves += positive(R - e * (f - rho) / (2 * m), l, r, (m, s))
            tested += 1
    print(tested, "ordinary inequalities, Bernstein leaves including rho", leaves, flush=True)


if __name__ == "__main__":
    data = json.loads((Path(sys.argv[1]) if len(sys.argv) > 1 else root / "joint.json").read_text())
    beta = Q(*data["beta"])
    data = data["records"]
    need(len(data) == 2)
    for i, rec in enumerate(data):
        check(rec, i, beta)
    print("All radial and pair tests PASS")
