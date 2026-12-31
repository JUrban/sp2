"""Numerical pair bound on the same grid."""

from repair import pair
from move import Sym
from scipy.optimize import linprog
import numpy as np

s = Sym()
A = pair()
assert np.all(s.cnt == A[0])
bounds = [(1, 1) if i == 0 else ((0, None) if ok else (0, 0)) for i, ok in enumerate(s.isok)]
L = linprog(-A[0], -A, np.zeros(len(A)), bounds=bounds, method="highs")
assert L.success
print("pair LP", -L.fun, "mean odd count", L.x @ (s.cnt * (s.cost % 2)))
