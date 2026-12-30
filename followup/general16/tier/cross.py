"""Independent expansion and root count for the two radial improvements."""

from pathlib import Path
from flint import fmpq as Q, fmpq_poly as P, ctx
from math import comb, factorial
from fractions import Fraction
import json
import sys
from hashlib import sha256

ctx.prec = 320
here = Path(__file__).resolve().parent
x = P([0, 1])


def check(p, l=0, r=None):
    if p(l) <= 0 or (r is not None and (l >= r or p(r) <= 0)):
        raise ArithmeticError(l, r)
    roots = p.complex_roots()
    if sum(m for _, m in roots) != p.degree():
        raise ArithmeticError("root count")
    for a, _ in roots:
        if a.real < l or (r is not None and a.real > r) or not a.imag.contains(0):
            continue
        raise ArithmeticError(a, l, r)
    print("positive", p.degree(), "roots tested", l, r, flush=True)


def lag(z, dual=False):
    return P(
        [
            Q((-1) ** i * factorial(7), factorial(i + 7))
            * sum(z[j] * comb(j, i) * ((-1) ** j if dual else 1) for j in range(i, len(z)))
            for i in range(len(z))
        ]
    )


case = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else here
proof = case / "claim.json"
digest, strict, finite, allocation = json.loads((case / "comparison.json").read_text())


def run(filename):
    raw = proof.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ArithmeticError("input digest")
    doc = json.loads(raw)
    z = json.loads((case / filename).read_text())
    if not z or any(type(v) != int for v in z):
        raise ArithmeticError("coefficient type")
    if doc["sigma"] != "16" or doc["h"] != 1:
        raise ArithmeticError("settings")
    N = 65535
    e = Q(doc["e"])
    eta = 4 + 2 * e
    G = doc["G"]
    p = lag(z)
    q = lag(z, True)
    a, b, c, d, e0 = doc["short_counts"]
    if min(a, b, c, d, e0) < 0 or any(type(x) is not int for x in (a, b, c, d, e0)):
        raise ArithmeticError("price type")
    paid = 7031 * a + 7161 * b + 7670 * c + 7220 * d + 7244 * e0
    bound = Q(2, 315) * (p[0] + Q(G[0][0][0], 2 * N) + Q(paid, N)) / q[0]
    h = strict if filename == "z.json" else finite
    if not 0 < bound < Q(str(Fraction(h))):
        raise ArithmeticError("quotient")
    print(filename, bound, flush=True)
    check(q)
    check(-p, 16 * eta)
    check(lag(doc["z"]) - p, 16, 16 * eta)
    if filename == "finite.json":
        b = json.loads((here.parent / "volume/radius3.json").read_text())
        s = lag(b)
        check(-lag(b, True), 24)
        v = q / q[0] - (s(x / 2) / s[0]) ** 2
        if v[0] or sum(b) <= 0:
            raise ArithmeticError("normalization")
        check(P(v.coeffs()[1:]))
        import flint

        volume = flint.arb.pi() ** 8 / (40320 * bound)
        if not volume > Q(str(Fraction(allocation))):
            raise ArithmeticError("allocation")
        print("volume", volume)


for f in ("z.json", "finite.json"):
    run(f)
print("CROSS PASS")
