"""Regenerate the two rescaled 16D certificates. Numerical search only.

The verification in check.py works without any numerical optimization.
"""
from copy import deepcopy
from fractions import Fraction
import json
from math import factorial, sqrt
import sys
import numpy as np

from check import HERE, SPRINT, read

sys.path.insert(0, str(SPRINT / 'a19/bv3'))
from certificate import Q, approx, dyad, number, polynomial
from export import encode
from weighted import augment
from weighted_fit import fit

# The multipliers were chosen by bracketing the C verifier's triple test.
FACTORS = (10249, 11870, 16889)
SHIFTS = ("579393/2500000", "666557/2500000", "486831/2000000")
TANGENTS = ("1", "99791/100000", "19943/20000")


def rescale(w, factor):
    b = w["b"]
    z = 1 + 2*number(b["b01"]) + number(b["b11"])
    rho = number(b["b11"])*Q(factor, 10000)
    L = polynomial(w)[1] - 1 - number(b["b00"])
    s = dyad(1/sqrt(approx((z-rho)**2 + 4*rho*L)))
    u = number(encode(s*rho))
    v = number(encode((s*z-1-u)/2 - dyad(1e-25)))
    assert 1+2*v+u < s*z
    new = deepcopy(w)
    new["b"] = dict(b11=encode(u), b01=encode(v), b00=encode(v*v/u + dyad(1e-20)))

    def scale(p):
        return encode(s*number(p))

    new["a"] = [scale(a) for a in new["a"]]
    for g in new["G"]:
        g["entries"] = [[scale(x) for x in row] for row in g["entries"]]
    return new


def reconstruct(caps, name):
    w = read("opus")
    w["caps"] = caps
    separate = name == "refined"
    shifts = SHIFTS if separate else (SHIFTS[0],)*3
    tangents = TANGENTS if separate else ("799/800",)*3
    rows = []
    for c, k, shift in zip(caps, w["powers"], shifts, strict=True):
        t = 1/(2*(1-dyad(float.fromhex(c["s0_hex"]))))
        m = Q((polynomial(c)[1]*10**6).ceil(), 10**6)
        rows.extend(augment([(t, m, k)], [c], Q(shift)))
    model, _, _ = fit(
        16, [(float(t), float(m), k) for t, m, k, _ in rows],
        amp=float(Fraction(w["amplitude"])),
        gamma=np.array([float(g) for _, _, _, g in rows]),
        tangent=np.array([float(Fraction(t)) for t in tangents]))
    for key in ("amplitude", "C", "costs", "laguerre"):
        w[key] = model[key]
    if separate:
        w.update(weighted=[dict(cap=c, power=k, self_shift=s, correction=True,
                                variance=True, tangent=r)
                           for c, k, s, r in zip(caps, w["powers"], shifts, tangents, strict=True)],
                 shells=[], caps=[])
        for key in ("tangent", "self_shift", "powers", "correction"):
            del w[key]
    else:
        w.update(tangent=tangents[0], self_shift=shifts[0])
    z = list(map(Fraction, w["laguerre"]))
    total = sum(z) + Fraction(w["C"]) + sum(map(Fraction, w["costs"]))
    h0 = sum((-1)**i * p for i, p in enumerate(z))
    endpoint = (Fraction(w["s0"])/8)**8 * total / (factorial(8)*h0)
    w["upper"] = f"0.{1 + int(endpoint*10**15):015d}"
    return w


if __name__ == "__main__":
    caps = [rescale(c, factor) for c, factor in zip(read("opus")["caps"], FACTORS, strict=True)]
    for name in ("dropin", "refined"):
        w = reconstruct(caps, name)
        expected = read(name)
        diff = [k for k in sorted(w.keys() | expected.keys()) if w.get(k) != expected.get(k)]
        if diff:
            print(name, "differs in", diff)
            print("Run check.py for a rigorous replay of the archived certificate.")
            sys.exit(1)
        print(name, "all certificate fields reproduced", w["upper"])
