"""Eliminate H from two of the inequalities in response/response.pdf."""

import json
from fractions import Fraction as Q
from pathlib import Path
from math import factorial

here = Path(__file__).resolve().parent
data = here.parent / "response" / "data"
claim = json.loads((here / "claim.json").read_text())
z = json.loads((here / "z.json").read_text())
N = 65535
paid = sum(q * m for q, m in zip(claim["taper_counts"], [7040, 7045, 7070], strict=True))
b = (
    Q(256, factorial(8))
    * (sum(z) + Q(2 * paid + claim["G"][0][0][0], 2 * N))
    / (sum(z[::2]) - sum(z[1::2]))
)
print("Upper density", b)


def affine(name):
    d = json.loads((data / ("b" + name + ".json")).read_text())
    z = d["z"]
    assert d.get("shift", 0) == 0 and Q(d["M"]) == Q(name) and d["eta"] > 0
    slope = Q(5000 * factorial(8) * (sum(z[::2]) - sum(z[1::2])), 256 * d["eta"])
    intercept = Q(-5000 * sum(z) - d["top"], d["eta"])
    assert slope > 0
    return slope, intercept


x, y = map(Q, ["500", "517"])
s0, t0 = affine("500")
s1, t1 = affine("517")
A = s0 * b + t0
B = s1 * b + t1
assert A > 0 > B
K = (y * A - x * B) / (A - B)
H = (A - B) / (y - x)
print("Threshold", K, float(K))
print("Intersection H", float(H))
k = K * 1000 // 1
m = Q(k, 1000)
assert x < m < K < y
print("Test", m)
# Sum the two inequalities with weights (y-m),(m-x).
a = Q(y - m, y - x)
assert 0 < a < 1
aa = a * s0 + (1 - a) * s1
bb = a * t0 + (1 - a) * t1
limit = -bb / aa
assert 0 < limit < b
print("Under this test", limit, float(limit))
print("PASS")
