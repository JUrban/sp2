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


def half(m, V):
    # Half of the symmetric quadratic form via its lower triangle.
    return sum(
        v * m[i][j] * V[j] / (2 if i == j else 1) for i, v in enumerate(V) for j in range(i + 1)
    )


def cheb(t, k):
    basis = [P([1])]
    for i in range(1, k):
        basis.append(
            sum(comb(i, 2 * j) * (t * t - 1) ** j * t ** (i - 2 * j) for j in range(i // 2 + 1))
        )
    return basis


case = here
proof = here.parents[1] / "solo16/universal/weighted9/claim.json"
digest = "dec53b2cc011c8ee8ad937d01ed6ffc0b102bc59b5f2c45bb79936db65468e79"
strict, finite, allocation = "0.022455112759", "0.022455122251", "10.4800422696859"
if len(sys.argv) > 1:
    case = Path(sys.argv[1]).resolve()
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
    T, e = Q(doc["T"]), Q(doc["e"])
    eta = 4 + 2 * e
    G = doc["G"]
    p = lag(z)
    q = lag(z, True)
    bound = Q(2, 315) * (p[0] + Q(G[0][0][0], 2 * N)) / q[0]
    h = strict if filename == "z.json" else finite
    if not 0 < bound < Q(str(Fraction(h))):
        raise ArithmeticError("quotient")
    print(filename, bound, flush=True)
    check(q)
    check(-p, 16 * eta)
    check(lag(doc["z"]) - p, 16 * T, 16 * eta)
    H = N * p(16 * x)
    t = (x - 1) / (T - 1)
    w = 1 - t
    V = [w * b for b in cheb(2 * t - 1, len(G[1]))]
    D = half(G[0], [P([1])] + V) - Q(G[0][0][0], 2)
    D += sum(half(a, V) * (1 if j % 2 == 0 else x) for j, a in enumerate(G[1:], 1))
    (a,) = doc["caps"]
    f = Q(a["f"])
    C = a["C"]
    E = D + 2 * w * (1 - f * t) ** a["m"] * half(C, cheb(2 * t - 1, len(C)))
    cut = 1 + (T - 1) / f
    # Multiply the short test by exp(8r). Between zero and T, 8r<=16.
    series = P([Q(8**j, factorial(j)) for j in range(109)])
    tail = Q(16**109, factorial(109)) / (1 - Q(16, 110))
    if T > 2 or not 1 < cut < T:
        raise ArithmeticError("domain")
    tests = [(1, cut, E), (cut, T, D)]
    if "diamond" in doc:
        point = Q("2009/2000")
        if not point < cut or not 1 <= doc["diamond"] <= 10**9:
            raise ArithmeticError("overlap price")
        C = Q(291600, 10**15) * doc["unit"] * doc["diamond"]
        boost = w * C * (1 - (Q(2000, 9) * (x - 1)) ** 6)
        tests[0:1] = [(1, point, E + boost), (point, cut, E)]
    for l, r, j in tests:
        check(-H - series * j, l, r)
        check(-H - (series + tail) * j, l, r)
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
