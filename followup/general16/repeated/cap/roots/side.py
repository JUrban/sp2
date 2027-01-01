"""Three-point test in the section over one unit root."""

from itertools import combinations_with_replacement
import sys
import cvxpy as cp
import numpy as np
from scipy.special import eval_gegenbauer


def z(m, h, x):
    return float(eval_gegenbauer(h, (m - 2) / 2, x) / eval_gegenbauer(h, (m - 2) / 2, 1.0))


def run(H, penalty, ax=3):
    T = np.arange(-ax, 2, dtype=int).tolist()
    M = 3
    keys = [
        v for v in combinations_with_replacement(T, 3) if M**3 + 2 * np.prod(v) >= M * np.dot(v, v)
    ]
    D = cp.Variable(len(T), nonneg=True)
    U = cp.Variable(len(keys), nonneg=True)
    m = cp.Variable()
    c = []
    n = cp.sum(D) + 1.0
    O = D[0] if T[0] == -3 else 0
    c += [n <= 500.0, m >= n]
    for h in range(1, H + 1):
        c.append(1 + np.array([z(15, h, t / 3) for t in T]) @ D >= 0)
    for h in range(H + 1):
        B = []
        L = T if h == 0 else [t for t in T if t != -3]
        for x in L:
            row = []
            for y in L:
                a = D[T.index(x)] if x == y else 0.0
                for t in T:
                    k = tuple(sorted([x, y, t]))
                    if k not in keys:
                        continue
                    v = (
                        1.0
                        if not h
                        else z(14, h, (M * t - x * y) / np.sqrt((9 - x * x) * (9 - y * y)))
                    )
                    a = a + U[keys.index(k)] * v
                row.append(a)
            if h == 0:
                row.append(10 * D[T.index(x)])
            B.append(row)
        if h == 0:
            B.append([10 * x for x in D] + [100.0])
        c.append(cp.bmat(B) >> 0)
        if h == 0 and T[0] == -3:
            c.append(U[keys.index((-3, -3, -3))] == 0) if (-3, -3, -3) in keys else None
            c.append(O <= 1)
    if T[0] == -3 and penalty > 1.0e6:
        c.append(O == 0)
    obj = n - penalty * O
    p = cp.Problem(cp.Maximize(obj), c)
    p.solve(solver="CLARABEL", max_threads=1)
    print(H, penalty, ax, p.status, p.value, "n", n.value, "d", D.value)


if __name__ == "__main__":
    for a, b in [(2, 0), (3, 0.2), (3, 0.25), (3, 0.5)]:
        run(int(sys.argv[1]), b, a)
