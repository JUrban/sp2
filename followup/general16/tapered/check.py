"""Verify the comparison with the entire radial function on its used interval."""

import sys, json
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from math import factorial
from fractions import Fraction

assert __debug__
top = Path(__file__).resolve().parents[1]
case = Path(sys.argv[1]) if len(sys.argv) > 1 else top / "tapered"
ref = run_path(str(top / "radial/check.py"))
segment, ray, expand, Q, x = [ref[k] for k in ("segment", "ray", "expand", "Q", "x")]
digest, ceiling, finite, target = json.loads((case / "comparison.json").read_text())
raw = (case / "claim.json").read_bytes()
assert sha256(raw).hexdigest() == digest
doc = json.loads(raw)
assert Q(doc["sigma"]) == 16 and Q(doc["T"]) > 1
print("Local certificate", digest)
assert "short_counts" not in doc
eta = doc["taper_counts"]
assert all(type(a) == int and a >= 0 for a in eta)
paid = sum(a * v for a, v in zip(eta, [7040, 7045, 7070], strict=True))
intercept = Q(doc["G"][0][0][0] + 2 * paid, 131070)
end = 4 + 2 * Q(doc["e"])
old = expand(doc["z"])(16 * x)

for name, bound in [("z", ceiling), ("finite", finite)]:
    z = json.loads((case / (name + ".json")).read_text())
    assert z and all(type(a) == int for a in z)
    q = expand(z, True)
    p = expand(z)(16 * x)
    assert q(0) > 0
    ratio = Q(256, factorial(8)) * (p(0) + intercept) / q(0)
    assert 0 < ratio < Q(str(Fraction(bound)))
    print(name, ratio, flush=True)
    print("Nonnegative transform", ray(q))
    print("Comparison throughout the used interval", segment(old - p, 1, end))
    print("Nonpositive tail", ray(-p(x + end)))
    print("PASS  density <", bound, flush=True)

coeff = json.loads((top / "volume/radius3.json").read_text())
assert all(type(v) == int for v in coeff) and sum(coeff) > 0
b = expand(coeff)
print("Physical multiplier", ray(-expand(coeff, True)(24 + x)))
v = q / q(0) - (b(x / 2) / b(0)) ** 2
assert v(0) == 0
print("Spectral multiplier", ray(v // x))
pi = Q("3141592653589793/1000000000000000")
assert pi**8 / (factorial(8) * ratio) > Q(str(Fraction(target)))
print("PASS  volume per point >", target)
