"""Small algebra checks for odd.tex. The limiting argument is analytic."""

from pathlib import Path
import runpy

import sympy as sp

G = runpy.run_path(str(Path(__file__).resolve().parents[2] / "phase_check.py"))
state, move, modulate = [G[t] for t in ("state", "move", "modulate")]
x, a, b, c = [G[t] for t in ("x", "a", "b", "c")]

# U M_x U^-1 on translated Gaussians of dimension 16.
z = move(modulate(move(state, -1), x))
target = (1, a, b + (2 * a + 1) * x, c + 4 * b * x + (4 * a + 2) * x**2)
assert z == G["reduce_gaussian"](target)
# U on first-degree Gaussians by differentiating in b at 0.
Q, A, B, C = move(state)
assert sp.cancel(Q.subs(b, 0) * B.diff(b).subs(b, 0) - (1 - 2 * a) ** -9) == 0
assert sp.cancel(A - a / (1 - 2 * a)) == 0
assert Q.diff(b).subs(b, 0) == C.diff(b).subs(b, 0) == 0
print("Weyl shift and first angular power OK")

T = sp.Matrix([[1, 1], [0, 1]])
L = sp.Matrix([[1, 0], [-2, 1]])
S = sp.Matrix([[0, -1], [1, 0]])
assert T.det() == L.det() == 1
assert S * T**2 * S.inv() == L
assert (T * L) ** 2 == -sp.eye(2)
# Three cosets modulo the matrices with even lower left coefficient, up to sign.
cosets = [sp.eye(2), S, S * T]
assert all((u * v.inv())[1, 0] % 2 for u in cosets for v in cosets if u != v)
for m in [S, T]:
    assert all(
        sum((u * m * v.inv())[1, 0] % 2 == 0 for v in cosets) == 1 for u in cosets
    )
# Wronskian transform and two orders with q=exp(pi i z).
j, k = sp.symbols("j k")
y = sp.Matrix(2, 2, sp.symbols("u:4"))
for m in [T, L]:
    P = m * y * sp.Matrix([[j**9, 9 * k * j**10], [0, j**11]])
    assert sp.expand(P.det() - j**20 * y.det()) == 0
assert 12 * (4 + 4 + 2 * (2 + 0)) > 60 * 2
print("modular generators, weight and order check OK")

# Phase expansion after the square of the frequency step.
p, s = sp.symbols("p s")
assert (
    sp.expand((p * s - 1) ** 2 - (p - 1) ** 2 - (s - 1) * (p**2 * (1 + s) - 2 * p)) == 0
)
print("quadratic frequency factor OK")
