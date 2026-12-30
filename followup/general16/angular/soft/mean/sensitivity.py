"""Effect of the square and the diagonal reserve. Sampled radial profiles only."""

from pathlib import Path
import sys
import numpy as np
from itertools import combinations_with_replacement

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from profiles import measures

D = Path(__file__).with_name("data.txt").read_text().splitlines()
l, p = [np.fromstring(line, sep=" ") / 1e9 for line in D[1:3]]


def compare(s, b):
    x = (s - 4) / 2
    h = 1 + x / 2
    phi = (1 - x) / h**5
    T = b @ (phi * (1 - x / 2) * (1 - x * x / 3) / (1 + x / 20 + 17 * x * x / 50))
    V = np.column_stack(((1 - x) ** 3, 3 * x * (1 - x) ** 2, 3 * x * x * (1 - x), x**3))
    L = V @ l
    U = b @ (phi * L)
    charge = p[0] * (1 - x) ** 6 + p[1] * (1 - x) ** 9
    diag = 0
    for i, r in enumerate(D[3:]):
        M = np.empty((4, 4))
        for (u, v), m in zip(
            combinations_with_replacement(range(4), 2), np.fromstring(r, sep=" ") / 1e9
        ):
            M[u, v] = M[v, u] = m
        diag += np.sum(V * (V @ M), axis=1) * h**i
    score = 8049 / 8315**2 * (b @ (phi * (2 * 8315 * L - phi * diag - 576 * charge)))
    penalty = 8049 * (U / 8315 - 1) ** 2
    return T, U, penalty, score - T, 8049 - score - penalty


print("profile          weight     second    penalty   diagonal      slack")
for name, s, b, rho in measures(np.arange(4, 102, 2), 32):
    take = (s >= 4 - 1.0e-10) & (s <= 6)
    print(f"{name:10s}", *(f"{v:10.4f}" for v in compare(s[take], b[take])))
print(f"{'BW':10s}", *(f"{v:10.4f}" for v in compare(np.array([4.0]), np.array([4320.0]))))
