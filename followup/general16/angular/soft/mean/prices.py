"""All-degree obstructions on the contact sphere for different edge budgets."""

from fractions import Fraction as Q
import runpy
from pathlib import Path

assert __debug__
T = runpy.run_path(str(Path(__file__).resolve().parents[1] / "whole" / "scale.py"))
for K, d, I, rhs in [
    (573, 10000, [-9874, -4990, -1757, 1363], 781010),
    (533, 10000, [-9726, -5062, -1876, 1136], 737516),
    (518, 2000, [-1932, -1020, -387, 208], 721004),
    (280, 10000, [-6544, -3415, -245], 434730),
]:
    X = [Q(i + e, d) for i in I for e in [0, 1]] + [Q(1, 4), Q(1, 2)]
    P = [T["values"](t) for t in X]
    degrees = [*range(1, 9), 11] if len(I) == 4 else list(range(1, 8))
    b = T["solve"]([[a[k] for a in P[:-1]] + [-1 - K * P[-1][k]] for k in degrees]) + [Q(K)]
    assert all(-1 <= x <= Q(1, 4) for x in X[:-1]) and min(b) > 0
    assert 1 + sum(b) > Q(rhs, 100)
    assert all(1 + sum(t * a for t, a in zip(b, col)) >= 0 for col in zip(*P))
    bound = sum(a * T["envelope"](t) for a, t in zip(b, X))
    assert bound < 1
    print("budget", K, "masses", len(b), "total above", Q(rhs, 100), "tail majorant below one")
