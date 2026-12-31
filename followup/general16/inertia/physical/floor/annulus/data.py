"""The contact counts, one chord interval and the unpriced three-point comparison."""

import sys
import json
from pathlib import Path
from math import comb, factorial
from hashlib import sha256
from flint import arb_poly as Poly

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
from positive import *

G = here.parents[3]
T = Q("1.61")
radius = Q("4.05")
scale = 10**22


def coefficients():
    A, B, d = read()
    opts = dict(rho=d, max_norm=max_norm, mass=max_mass)
    _, V = check.finite(A, B, **opts)
    ctx.prec = 1800
    n = counts.n = 384
    p = Poly(list(counts.coefficients(B, V, **opts))) * ball(rho / d)
    v = check.volumes()[1]
    eps = check.tail(n, ball(check.Z * radius)) * (max_mass + max_norm * v) + v * R("1e-14")
    assert eps < R("4e-11")
    return [(x, ball(y * rho / d)) for x, y in A], p


def integral(p, a, b):
    # Density polynomial in r=squared length / 4.
    A, B = ball(a), ball(b)
    return (
        8
        * check.volumes()[0] ** 2
        * sum(c * (B ** (j + 8) - A ** (j + 8)) / (j + 8) for j, c in enumerate(p.coeffs()))
    )


def absolute(p, a, b, n):
    if not isinstance(p, Poly):
        return abs(p)
    h = ball((b - a) / (2 * n))
    return max(
        sum(abs(x) for x in p(Poly([ball(a) + (2 * i + 1) * h, h])).coeffs()) for i in range(n)
    )


def smooth(p, f, a, b, n=1):
    err = R("4e-11") * check.volumes()[0] ** 2 * ball(b**8 - a**8) * absolute(f, a, b, n)
    return integral(p * f, a, b) + R(0, err)


def annulus(A, p):
    a = Q("9.6") / 4
    b = Q("12.25") / 4
    assert not any(a < s < b for s, w in A)
    L = smooth(p, R(1), a, b)
    print("open chord interval", L.str(12))
    assert 117317 < L < 117318
    for e, D, K in [(Q(0), 5152, 28), (Q(".01"), 5580, 29), (Q(".025"), 6370, 30)]:
        f = 1 + e / 4
        n = sum(w for s, w in A if s <= f)
        if e:
            n += smooth(p, R(1), Q(1), f)
        minimum = n * (n - D) / K
        print("excess", e, "count", n.str(12), "required", minimum.str(12))
        assert minimum > 150000


def claim():
    source = (G / "tapered" / "claim.json").read_bytes()
    assert (
        sha256(source).hexdigest()
        == "b46855a212bd44518cfc622f96a9253d1d8bf502dc28d72da04f0eec2dc41608"
    )
    a = json.loads(source)
    assert a["unit"] == scale and Q(a["T"]) == T and a["h"] == 1 and Q(a["sigma"]) == 16
    assert 4 + 2 * Q(a["e"]) == radius
    return a


def bilinear(M, v):
    assert len(M) == len(v)
    return sum(x * sum(y * c for y, c in zip(v, row, strict=True)) for x, row in zip(v, M))


def diagonal(doc):
    x = Poly([-1, 1]) * ball(1 / (T - 1))
    w = 1 - x
    t = 2 * x - 1
    B = doc["G"][0]
    v = [Poly([1]), t]
    while len(v) < len(B) - 1:
        v.append(2 * t * v[-1] - v[-2])
    c = sum(b * u for b, u in zip(B[0][1:], v, strict=True))
    M = [[row[1:] for row in B[1:]]] + doc["G"][1:]
    L = sum(bilinear(g, v) * Poly([0, 1]) ** (j % 2) for j, g in enumerate(M))
    D = (w * c + w * w * L * ball(Q(1, 2))) * ball(Q(1, scale))
    (cap,) = doc["caps"]
    f = Q(cap["f"])
    C = cap["C"]
    E = w * (1 - x * ball(f)) ** cap["m"] * bilinear(C, v[: len(C)]) * ball(Q(1, scale))
    return ball(Q(B[0][0], 2 * scale)), 1 + (T - 1) / f, D, E


def long_edge(doc):
    z = doc["z"]
    h = Poly(
        [
            ball(
                Q(
                    65535 * 5040 * (-16) ** j * sum(t * comb(k, j) for k, t in enumerate(z)),
                    scale * factorial(j + 7),
                )
            )
            for j in range(len(z))
        ]
    )
    c = (radius + T) / 2
    n = 220
    p = (
        Poly([R((-8) ** j) / factorial(j) for j in range(n)])(Poly([-ball(c), 1]))
        * (-8 * ball(c)).exp()
    )
    eps = R(10) ** n / factorial(n) * absolute(h, T, radius, 1)
    assert 4 * (radius - T) < 10 and eps < R("1e-38")
    return h, h * p


def local(A, p):
    doc = claim()
    start, B, D, E = diagonal(doc)
    H, F = long_edge(doc)
    disc = sum(w * (D(ball(s)) + (E(ball(s)) if s < B else 0)) for s, w in A if s < T)
    adj = sum(w * H(ball(s)) * (-8 * ball(s)).exp() for s, w in A if T <= s <= radius)
    short = smooth(p, D + E, Q(1), B, 32) + smooth(p, D, B, T, 32)
    long = smooth(p, F, T, radius, 128) + R(0, "1e-14")
    print("constant", start.str(12), "atoms", disc.str(12), (-adj).str(12))
    print("continuous", short.str(12), (-long).str(12))
    print(
        "atoms alone",
        (start + disc - adj).str(12),
        "all",
        (start + disc - adj + short - long).str(12),
    )
    assert start + disc - adj > 659
    assert start + disc - adj + short - long < -152


if __name__ == "__main__":
    assert __debug__
    A, p = coefficients()
    annulus(A, p)
    local(A, p)
    print("PASS")
