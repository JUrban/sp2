"""Exact small calculations in the reciprocal integrality proof."""

import sympy as sp

s, t, u = sp.symbols("s t u")
moments = [1, 0, s**2 / 16, 0, s**4 / 96]
ann = sp.Poly((t - s) * (t - s + 2) * (t - s + 3) * (t - s + 4), t)
expected = sum(ann.nth(k) * m for k, m in enumerate(moments))
cubic = 133 * s**3 - 1026 * s**2 + 2652 * s - 2304
assert sp.expand(96 * expected - s * cubic) == 0
assert sp.discriminant(cubic.diff(s), s) < 0
assert cubic.subs(s, sp.Rational(5, 2)) == -sp.Rational(67, 8)
print("shell polynomial", sp.factor(expected))
pi_lower = sp.Rational(314, 100)
assert 4**4 * sp.factorial(9) < 10**4 * pi_lower**8
print("Blichfeldt product < 10")
g = (1 - u) + (1 - u) ** 2 + 14 * (1 - u) ** 3
r = sp.integrate(4 * u**8 * g.diff(u) ** 2, (u, 0, 1)) / sp.integrate(u**7 * g**2, (u, 0, 1))
assert r == sp.Rational(23760, 193) and 2 * r < 25 * pi_lower**2
print("Rayleigh quotient", r, "reciprocal cutoff 25/2")
rows = [[(-1) ** ((a & b).bit_count()) for b in range(16)] for a in range(16)]
H = sp.Matrix(rows)
assert H * H.T == sp.eye(16) * 16
U = sp.Matrix([[int(x) for x in word] for word in ["11110000", "11001100", "10101010", "20000000"]])
assert U * U.T % 2 == sp.zeros(4)
for mask in range(1, 16):
    v = sp.Matrix(1, 4, [(mask >> j) & 1 for j in range(4)]) * U
    assert (v * v.T)[0] % 4 == 0
    assert not (sum(v) % 4 == 0 and len({x % 2 for x in v}) == 1)
print("orthogonal rows and singular subspace PASS")
