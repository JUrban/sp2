"""Univariate refinements of the weighted9 certificate, using python-flint."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from math import factorial
from flint import fmpq as Q, fmpq_poly as P
import json
import sys

here = Path(__file__).resolve().parent
proof = here.parents[1] / "solo16/universal/weighted9/claim.json"
digest = "dec53b2cc011c8ee8ad937d01ed6ffc0b102bc59b5f2c45bb79936db65468e79"
x = P([0, 1])
N = 65535
claim = "0.022455112759"


def need(ok):
    if not ok:
        raise ArithmeticError("test failed")


def ray(p, depth=0):
    a = p.numer().coeffs()
    need(a and a[0] >= 0 and a[-1] > 0 and depth < 100)
    if min(a) >= 0:
        return 1
    # Map via t=1+2x or via t=1/(1+2x) with denominators cleared.
    b = P(p.coeffs()[::-1])
    return ray(p(1 + 2 * x), depth + 1) + ray(b(1 + 2 * x), depth + 1)


def segment(p, l, u):
    need(l < u and p(l) > 0 and p(u) > 0)
    # First map to [0,1], then put the new variable equal to 1/(1+x).
    b = p(l + (u - l) * x)
    return ray(P(b.coeffs()[::-1])(1 + x))


def expand(z, odd=False):
    a, b, p = P([]), P([1]), P([])
    for j, w in enumerate(z):
        p += (-w if odd and j % 2 else w) * b
        a, b = b, ((2 * j + 8 - x) * b - j * a) / (j + 8)
    return p


def vec(w, n):
    t = 2 * w - 1
    a = [P([1]), t]
    while len(a) < n:
        a.append(2 * t * a[-1] - a[-2])
    return a[:n]


def quad(m, v):
    need(len(v) == len(m) and all(len(row) == len(m) for row in m))
    return sum(u * c * w for u, row in zip(v, m) for c, w in zip(row, v))


def tests(z, doc, ceiling=claim):
    T, e = Q(doc["T"]), Q(doc["e"])
    need(Q(doc["sigma"]) == 16 and doc["h"] == 1)
    need(1 < T < 2 and 0 < e <= Q(1, 25 if doc.get("shares") in ("adaptive", "trace", "wide", "flat") else 100))
    G = doc["G"]
    q = expand(z, True)
    p = expand(z)
    need(q(0) > 0)
    cost = p(0) + Q(G[0][0][0], 2 * N)
    ratio = Q(256, factorial(8)) * cost / q(0)
    need(0 < ratio < Q(str(Fraction(ceiling))))
    print("Density quotient", ratio)
    print("Spectral ray", ray(q))
    H = p(16 * x) * N
    old = expand(doc["z"])(16 * x) * N
    end = 4 + 2 * e
    print(
        "Comparison with weighted9"
        if proof.parent.name == "weighted9"
        else "Comparison with " + proof.parent.name,
        segment(old - H, T, end),
    )
    print("Discarded tail", ray(-H(x + end)))
    w = (x - 1) / (T - 1)
    V = [(1 - w) * t for t in vec(w, len(G[1]))]
    D = (quad(G[0], [1] + V) - G[0][0][0]) / 2
    for j, M in enumerate(G[1:], 1):
        D += quad(M, V) * (x if j % 2 else 1) / 2
    (a,) = doc["caps"]
    f = Q(a["f"])
    need(f > 1)
    C = a["C"]
    mark = 1 + (T - 1) / f
    D2 = (1 - w) * (1 - f * w) ** a["m"] * quad(C, vec(w, len(C)))
    # c exp(-8r) is bounded between c times the two consecutive sums, in either order.
    terms = [Q((-8) ** i, factorial(i)) for i in range(135)]
    segs = [(1, mark, D + D2), (mark, T, D)]
    if "diamond" in doc:
        cut = Q(2009, 2000)
        need(cut < mark and 0 < doc["diamond"] <= 10**9)
        add = (
            Q(doc["diamond"] * doc["unit"], 10**15)
            * 540**2
            * (1 - w)
            * (1 - ((x - 1) / (cut - 1)) ** 6)
        )
        segs[0:1] = [(1, cut, D + D2 + add), (cut, mark, D + D2)]
    for lo, hi, d in segs:
        print("Diagonal", lo, hi, *[segment(-d - H * P(t), lo, hi) for t in (terms, terms[:-1])])
    print("PASS  density <", ceiling)
    return q, ratio


if __name__ == "__main__":
    case = here
    fclaim = "0.022455122251"
    target = "10.4800422696859"
    if len(sys.argv) > 1:
        case = Path(sys.argv[1]).resolve()
        proof = case / "claim.json"
        digest, claim, fclaim, target = json.loads((case / "comparison.json").read_text())
    raw = proof.read_bytes()
    need(sha256(raw).hexdigest() == digest)
    print("Local certificate", digest)
    z = json.loads((case / "z.json").read_text())
    need(z and all(type(v) == int for v in z))
    doc = json.loads(raw)
    tests(z, doc, claim)
    f = json.loads((case / "finite.json").read_text())
    need(f and all(type(v) == int for v in f))
    q, ratio = tests(f, doc, fclaim)
    coeff = json.loads((here.parent / "volume/radius3.json").read_text())
    need(all(type(v) == int for v in coeff) and sum(coeff) > 0)
    b = expand(coeff)
    print("Physical multiplier", ray(-expand(coeff, True)(24 + x)))
    v = q / q(0) - (b(x / 2) / b(0)) ** 2
    need(v(0) == 0)
    print("Spectral multiplier", ray(v // x))
    pi = Q("3141592653589793/1000000000000000")
    need(pi**8 / (factorial(8) * ratio) > Q(str(Fraction(target))))
    print("PASS  volume per point >", target)
