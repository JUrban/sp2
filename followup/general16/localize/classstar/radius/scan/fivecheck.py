"""Independent construction at the next shell. NumPy with integer operations."""

from gridspace import grid, label
from itertools import chain
import numpy as np
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Enable assertions")


def layer(s):
    X = np.fromiter(chain.from_iterable(grid(s)), dtype=np.int8).reshape(-1, 16)
    assert ((X * X).sum(1) == 4 * s).all()
    return X


def without(X, Y, b):
    if not len(X):
        return X
    return np.vstack([T[~(T @ Y.T > b).any(1)] for T in np.array_split(X, 1 + len(X) // 256)])


R, Y, D, F = map(layer, range(2, 6))
x = np.array([1 - i % 2 for i in range(16)], np.int8)
a = int(label(x[None, :])[0])
b = 13
B = R[(label(R) == b) & (R @ x < 0)]
assert len(B) == 16
Y = Y[label(Y) == a ^ b]
D = D[np.isin(label(D), [a, b])]
F = F[label(F) == a ^ b]
assert (len(Y), len(D), len(F)) == (512, 7680, 18432)

for v in [15, 16]:
    H = np.vstack([x, B[:v]])
    E = without(Y, H, 2)
    U = without(without(D, H, 4), E, 6)
    T = without(without(F, H, 6), U, 10)
    Z = np.vstack([H, E, U, T])
    W = (Z * Z).sum(1)
    for ids in np.array_split(np.arange(len(Z)), 60):
        q = W[ids, None] + W[None, :] - 2 * (Z[ids] @ Z.T)
        q[np.arange(len(ids)), ids] += 16
        assert q.min() >= 16
    m, n, d, f = map(len, (H, E, U, T))
    assert (m, n, d, f) == {15: (16, 271, 1575, 9776), 16: (17, 256, 1680, 9200)}[v]
    A = Q(135 * (16 * m + n - 512), 16 * (120 * m - d))
    B0 = Q(15 * (f - 36 * n), 64 * (120 * m - d))
    print("counts", m, n, d, f, "s >= ", A, "+", B0, "times b")
    assert A + Q(18, 53) * B0 == Q(315, 848)
print("PASS")
