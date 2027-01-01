"""Conditional Delsarte test when all outer vectors pair oddly with every antipodal axis."""

from math import comb
from scipy.optimize import linprog
import numpy as np
from triangle import gegen


def kw(n):
    return np.array(
        [
            [
                sum((-1) ** i * comb(d, i) * comb(n - d, j - i) for i in range(j + 1)) / comb(n, j)
                for d in range(n + 1)
            ]
            for j in range(n + 1)
        ]
    )


def bound(k, even=False, deg=26):
    n = 16 - k
    D = 24 - k
    pairs = [
        (d, x)
        for d in range(k + 1)
        for x in range(-6, 3, 2 if even else 1)
        if abs(4 * x - k + 2 * d) <= D
    ]
    if n == 1:
        pairs = [(d, x) for d, x in pairs if abs(4 * x - k + 2 * d) == D]
    for i, (d, x) in enumerate(pairs):
        if d == k and x == -6:
            assert (4 * x - k + 2 * d) == -D
    d, x = np.array(pairs).T
    t = (4 * x - k + 2 * d) / D
    B = gegen(n, t, deg if n > 1 else 1)
    K = kw(k)[:, d]
    C = (B[:, None, :] * K).reshape(-1, len(d))[1:]
    z = linprog(-np.ones(len(d)), -C, np.ones(len(C)))
    assert z.success
    return 1 - z.fun, pairs, z


if __name__ == "__main__":
    for k in range(16):
        ans = []
        for even in [True, False]:
            n, p, z = bound(k, even)
            ans.append(round(n, 6))
        print(k, 512 - 32 * k, *ans)
