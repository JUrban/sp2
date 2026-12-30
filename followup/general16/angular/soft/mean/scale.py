"""Price of the common-contact cap by itself. All degrees, rational."""

from fractions import Fraction as Q
import runpy
from pathlib import Path

assert __debug__
T = runpy.run_path(str(Path(__file__).resolve().parents[1] / "whole" / "scale.py"))
X = [Q(i, 16000) for i in [-15814, -15813, -7978, -7976, -2799, -2796, 2207, 2210, 4000]] + [
    Q(1, 2)
]
assert all(-1 <= a <= Q(1, 4) for a in X[:-1])
P = list(map(T["values"], X))
b = T["solve"]([[A[k] for A in P[:-1]] + [-1 - 576 * P[-1][k]] for k in [*range(1, 9), 11]]) + [
    Q(576)
]
assert min(b) > 0
assert all(1 + sum(v * z for v, z in zip(b, col)) >= 0 for col in zip(*P))
assert 1 + sum(b) > Q(78424245, 10000)
bound = sum(v * T["envelope"](t) for v, t in zip(b, X))
assert bound < 1
print("Common-neighbor and pair test on the contact sphere must cost more than 7842.4245")
print("10 nonnegative masses, degrees 1 through 23 by recurrence and 24+ by an absolute majorant")
